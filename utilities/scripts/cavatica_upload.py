#!/usr/bin/env python3
"""
Upload workshop repo files to a Cavatica project.

Usage:
    python scripts/cavatica_upload.py --token <auth_token> --project <project_id>

    project_id format: "username/project-name" (e.g. "jsmith/lif-workshop")
    auth_token from: https://cavatica.sbgenomics.com/account/#developer
"""

import argparse
import hashlib
import os
import sys
from pathlib import Path

import requests

BASE_URL = "https://cavatica-api.sbgenomics.com/v2"
CHUNK_SIZE = 32 * 1024 * 1024  # 32 MB parts

SCRIPT_NAME = Path(__file__).name
REPO_ROOT = Path(__file__).resolve().parent.parent


def headers(token: str) -> dict[str, str]:
    return {"X-SBG-Auth-Token": token, "Content-Type": "application/json"}


def collect_files(root: Path) -> list[Path]:
    """Return all files, skipping hidden dirs and this script."""
    files = []
    for path in root.rglob("*"):
        if any(part.startswith(".") for part in path.parts[len(root.parts):]):
            continue
        if not path.is_file():
            continue
        if path.name == SCRIPT_NAME:
            continue
        files.append(path)
    return sorted(files)


def sanitize_folder_name(name: str) -> str:
    """Replace characters Cavatica disallows in folder names (slug format)."""
    return name.replace(".", "-")


def get_or_create_folder(token: str, project: str, folder_path: str) -> str | None:
    """Ensure a folder path exists in the project, return its ID (or None for root)."""
    if not folder_path:
        return None

    parts = [
        sanitize_folder_name(p)
        for p in folder_path.replace("\\", "/").strip("/").split("/")
    ]
    parent_id = None

    for part in parts:
        params: dict[str, str] = {"parent": parent_id, "name": part} if parent_id else {"project": project, "name": part}
        resp = requests.get(f"{BASE_URL}/files", headers=headers(token), params=params)
        resp.raise_for_status()
        items = resp.json().get("items", [])
        folders = [i for i in items if i.get("type") == "folder"]

        if folders:
            parent_id = folders[0]["id"]
        else:
            payload: dict[str, str] = {"name": part, "type": "folder"}
            if parent_id:
                payload["parent"] = parent_id
            else:
                payload["project"] = project
            r = requests.post(f"{BASE_URL}/files", headers=headers(token), json=payload)
            r.raise_for_status()
            parent_id = r.json()["id"]

    return parent_id


def get_existing_file_id(token: str, project: str, name: str, folder_id: str | None) -> str | None:
    """Return the file ID if a file with this name exists in the destination, else None."""
    params: dict[str, str] = {"parent": folder_id, "name": name} if folder_id else {"project": project, "name": name}
    resp = requests.get(f"{BASE_URL}/files", headers=headers(token), params=params)
    resp.raise_for_status()
    for item in resp.json().get("items", []):
        if item.get("type") == "file":
            return item["id"]
    return None


def upload_file(
    token: str,
    project: str,
    local_path: Path,
    dest_folder: str,
    conflict: list[str | None],
) -> None:
    """Upload a file. conflict is a one-element list used as a mutable cell for
    the user's standing choice: None = ask, 'overwrite' = always overwrite,
    'skip' = always skip."""
    file_size = local_path.stat().st_size
    num_parts = max(1, (file_size + CHUNK_SIZE - 1) // CHUNK_SIZE)
    folder_id = get_or_create_folder(token, project, dest_folder)

    existing_id = get_existing_file_id(token, project, local_path.name, folder_id)
    if existing_id:
        if conflict[0] is None:
            answer = input(
                f"  '{local_path.name}' already exists. Overwrite? [y/N/all/none] "
            ).strip().lower()
            if answer in ("all", "y all"):
                conflict[0] = "overwrite"
                answer = "y"
            elif answer in ("none", "n none"):
                conflict[0] = "skip"
                answer = "n"
        else:
            answer = "y" if conflict[0] == "overwrite" else "n"

        if answer != "y":
            print("  skipped.")
            return
        requests.delete(f"{BASE_URL}/files/{existing_id}", headers=headers(token)).raise_for_status()
        print("  deleted existing file, re-uploading...")

    # Step 1: initialise upload
    payload = {
        "name": local_path.name,
        "size": file_size,
        "part_size": CHUNK_SIZE,
    }
    if folder_id:
        payload["parent"] = folder_id
    else:
        payload["project"] = project

    resp = requests.post(f"{BASE_URL}/upload/multipart", headers=headers(token), json=payload)
    resp.raise_for_status()
    upload_id = resp.json()["upload_id"]

    etags = []
    with open(local_path, "rb") as f:
        for part_num in range(1, num_parts + 1):
            chunk = f.read(CHUNK_SIZE)

            # Step 2: get signed URL for this part
            r = requests.get(
                f"{BASE_URL}/upload/multipart/{upload_id}/part/{part_num}",
                headers=headers(token),
            )
            r.raise_for_status()
            upload_url = r.json()["url"]

            # Upload chunk directly to signed URL (no auth header)
            put_resp = requests.put(upload_url, data=chunk)
            put_resp.raise_for_status()
            etag = put_resp.headers.get("ETag", "").strip('"')

            # Step 3: report part
            requests.post(
                f"{BASE_URL}/upload/multipart/{upload_id}/part",
                headers=headers(token),
                json={"part_number": part_num, "response": {"headers": {"ETag": etag}}},
            ).raise_for_status()

            etags.append(etag)
            print(f"  part {part_num}/{num_parts} done", end="\r")

    # Step 4: complete upload
    requests.post(
        f"{BASE_URL}/upload/multipart/{upload_id}/complete",
        headers=headers(token),
    ).raise_for_status()

    print(f"  uploaded ({file_size:,} bytes)        ")


def main():
    parser = argparse.ArgumentParser(description="Upload workshop repo to Cavatica.")
    parser.add_argument("--token", required=True, help="Cavatica auth token")
    parser.add_argument("--project", required=True, help="Project ID (owner/name)")
    args = parser.parse_args()

    files = collect_files(REPO_ROOT)
    print(f"Found {len(files)} files to upload from {REPO_ROOT}\n")

    conflict: list[str | None] = [None]

    for local_path in files:
        rel = local_path.relative_to(REPO_ROOT)
        dest_folder = str(rel.parent) if rel.parent != Path(".") else ""
        print(f"→ {rel}")
        try:
            upload_file(args.token, args.project, local_path, dest_folder, conflict)
        except requests.HTTPError as e:
            print(f"  ERROR: {e.response.status_code} {e.response.text}", file=sys.stderr)
            sys.exit(1)

    print("\nDone.")


if __name__ == "__main__":
    main()

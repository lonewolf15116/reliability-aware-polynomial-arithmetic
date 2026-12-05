"""Verify byte-for-byte integrity of archived research artifacts (not scientific validity)."""
import hashlib
import json
from pathlib import Path

root = Path(__file__).resolve().parent
manifest = json.loads((root / 'MANIFEST.json').read_text(encoding='utf-8'))
errors = []
for entry in manifest['files']:
    p = root / entry['repository_path']
    if not p.is_file():
        errors.append(f'MISSING {p.relative_to(root)}')
        continue
    data = p.read_bytes()
    if len(data) != entry['bytes'] or hashlib.sha256(data).hexdigest() != entry['sha256']:
        errors.append(f'MISMATCH {p.relative_to(root)}')
for error in errors:
    print(error)
print(f'{len(manifest["files"])-len(errors)}/{len(manifest["files"])} archived files verified')
raise SystemExit(bool(errors))

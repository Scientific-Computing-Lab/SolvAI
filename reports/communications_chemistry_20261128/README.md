# Scientific release verification

`archive_verification.json` records SHA-256 digests and the 31 scientific files in each public archive. The current revision applies two author-approved SI rounding corrections and standardizes hydration-model terminology. The manuscript and SI were rebuilt locally after those edits. All 20 deposited CSVs remain byte-identical to the prior experimental release.

Run `make commschem-verify` for package, caption, source and numerical checks. Run `python3 scripts/verify_release_manifest.py` for the repository-wide artifact manifest. Manuscript and SI figures include complete captions. Private correspondence and editorial working notes are maintained locally outside this public directory.

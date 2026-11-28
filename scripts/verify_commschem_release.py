#!/usr/bin/env python3
"""Verify the current publication archives against the committed sources and data."""
from __future__ import annotations

import hashlib
import io
import json
from pathlib import Path
import re
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
PAPER = ROOT / 'paper/communications_chemistry_revision'
RELEASE = ROOT / 'release/communications_chemistry_20261128'
REPRO = ROOT / 'repro/communications_chemistry_20261128'
EVIDENCE = ROOT / 'reports/communications_chemistry_20261128'


def sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def check(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def caption_lines(text: str, command: str) -> list[str]:
    return [line.removeprefix(command) for line in text.splitlines() if line.startswith(command)]


def main() -> None:
    prior = {row['variant']: row for row in json.loads((EVIDENCE / 'archive_verification.json').read_text())}
    for mode in ('hybrid', 'deterministic'):
        path = RELEASE / f'SolvAI_editorial_revision_{mode}.zip'
        check(sha(path.read_bytes()) == prior[mode]['archive_sha256'], f'{mode}: archive differs from validated delivery')
        with ZipFile(path) as package:
            check(package.testzip() is None, f'{mode}: bad archive CRC')
            manifest = json.loads(package.read('release_manifest.json'))
            check(len(manifest['upload_files']) == 33, f'{mode}: unexpected upload count')
            for record in manifest['upload_files']:
                data = package.read(record['path'])
                check(len(data) == record['bytes'] and sha(data) == record['sha256'], f'{mode}: manifest mismatch: {record["path"]}')
            csv_names = [n for n in package.namelist() if n.startswith(('upload/source_data/', 'upload/supplementary_data/')) and n.endswith('.csv')]
            check(len(csv_names) == 20, f'{mode}: expected 20 data CSVs')
            for name in csv_names:
                check(package.read(name) == (REPRO / name).read_bytes(), f'{mode}: data mismatch: {name}')
            with ZipFile(io.BytesIO(package.read('upload/01_manuscript_source.zip'))) as source:
                check(source.testzip() is None, f'{mode}: bad source ZIP')
                article = source.read('main.tex').decode()
                journal = source.read('manuscript_submission.tex').decode()
                proofs = source.read('figure_proofs.tex').decode()
                captions = caption_lines(article, r'\caption{')
                check(len(captions) == 5, f'{mode}: missing full main captions')
                check(captions == caption_lines(journal, r'\captionof{figure}{') == caption_lines(proofs, r'\captionof{figure}{'), f'{mode}: caption mismatch')
                check(journal.index(r'\bibliography{references}') < journal.index(r'\section*{Figure legends}'), f'{mode}: journal legend order')
                for name in source.namelist():
                    if name == 'README_SOURCE.txt':
                        continue
                    if mode == 'hybrid' or name in ('supplementary_information.tex', 'references.bib', 'tables/new13.tex'):
                        check(source.read(name) == (PAPER / name).read_bytes(), f'{mode}: canonical source mismatch: {name}')
                for name in ('references.bib', 'tables/new13.tex'):
                    check(source.read(name) == (PAPER / name).read_bytes(), f'{mode}: bibliography/table mismatch')
            with ZipFile(io.BytesIO(package.read('upload/05_supplementary_software.zip'))) as software:
                check(software.testzip() is None, f'{mode}: bad software ZIP')
                if mode == 'hybrid':
                    for name in software.namelist():
                        check(software.read(name) == (REPRO / name).read_bytes(), f'{mode}: unpacked software mismatch: {name}')
                else:
                    check(not any('/imagegen/' in name for name in software.namelist()), 'deterministic: unexpected generated-asset directory')
            for name, upload in [('cover_letter.pdf', '03_transfer_cover_letter.pdf'), ('reviewer_response.pdf', '04_point_by_point_response.pdf')]:
                check(package.read('upload/' + upload) == (PAPER / 'letters' / name).read_bytes(), f'{mode}: letter mismatch: {name}')
        print(f'{mode}: 33 upload files, 20 CSVs, source/legend agreement and archive hashes PASS')
    print('Current Communications Chemistry release PASS; author-review decisions remain in release notes.')


if __name__ == '__main__':
    main()

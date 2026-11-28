"""Resume one public RDS with disjoint HTTP ranges; verify official final MD5."""
from __future__ import annotations

import concurrent.futures as cf
import datetime as dt
import hashlib
import json
import os
from pathlib import Path
import threading
import time
import urllib.request


BASE = Path(__file__).resolve().parents[2]
FOLDER = BASE / 'data/followup_2_3_20261116'
PART = FOLDER / 'Maas2026_seurat_single_cell.rds.part'
FINAL = FOLDER / 'Maas2026_seurat_single_cell.rds'
MANIFEST = FOLDER / 'Maas2026_rds_range_manifest.json'
LOG = FOLDER / 'Maas2026_rds_range_progress.jsonl'
PROVENANCE = FOLDER / 'Maas2026_seurat_single_cell.download.json'
URL = 'https://zenodo.org/records/18863971/files/seurat_single_cell.rds?download=1'
SIZE = 1833783189
EXPECTED_MD5 = '78d5a133968589dec6faf9bcdd562e3c'
PREFIX = 13631488
CHUNK = 16 * 1024 * 1024
MAX_WORKERS = 8
LOCK = threading.Lock()
RECEIVED = 0
START = time.monotonic()
STOP = threading.Event()


def utc():
    return dt.datetime.now(dt.timezone.utc).isoformat()


def emit(event, **fields):
    row = {'utc': utc(), 'event': event, **fields}
    with LOCK:
        with LOG.open('a', encoding='utf8') as f:
            f.write(json.dumps(row) + '\n')
    print(json.dumps(row), flush=True)


def save_manifest():
    tmp = MANIFEST.with_suffix('.tmp.json')
    tmp.write_text(json.dumps(state, indent=2), encoding='utf8')
    tmp.replace(MANIFEST)


def file_hash(path, offset=0, length=None, algorithm='sha256'):
    h = hashlib.new(algorithm)
    with path.open('rb') as f:
        f.seek(offset)
        while length is None or length > 0:
            b = f.read(1024 * 1024 if length is None else min(1024 * 1024, length))
            if not b:
                break
            h.update(b)
            if length is not None:
                length -= len(b)
    if length not in (None, 0):
        raise RuntimeError('Short local file during hashing')
    return h.hexdigest()


def download_chunk(item):
    global RECEIVED
    index, offset, length = item
    h = hashlib.sha256()
    got = 0
    started = time.monotonic()
    errors = []
    with PART.open('r+b', buffering=0) as f:
        f.seek(offset)
        for attempt in range(3):
            if STOP.is_set():
                raise RuntimeError('Download stopped')
            request_start = offset + got
            request_end = offset + length - 1
            try:
                request = urllib.request.Request(URL, headers={
                    'User-Agent': 'Meningioma-public-data-audit/1.0',
                    'Range': f'bytes={request_start}-{request_end}',
                })
                with urllib.request.urlopen(request, timeout=30) as response:
                    expected_range = f'bytes {request_start}-{request_end}/{SIZE}'
                    if response.status != 206 or response.headers.get('Content-Range') != expected_range:
                        raise RuntimeError('Server did not honor exact range; body not accepted')
                    while got < length:
                        if STOP.is_set():
                            raise RuntimeError('Download stopped')
                        b = response.read(min(64 * 1024, length - got))
                        if not b:
                            raise RuntimeError('Response ended before full range')
                        f.write(b)
                        h.update(b)
                        got += len(b)
                        with LOCK:
                            RECEIVED += len(b)
                break
            except Exception as exc:
                errors.append(repr(exc))
                if STOP.is_set() or attempt == 2:
                    raise RuntimeError(f'Chunk {index} failed after {got} bytes: {errors}') from exc
        f.flush()
    actual = file_hash(PART, offset, length)
    if actual != h.hexdigest():
        raise RuntimeError(f'Chunk {index} on-disk SHA256 mismatch')
    return {
        'index': index, 'offset': offset, 'length': length,
        'sha256': actual, 'seconds': round(time.monotonic() - started, 3),
        'completed_utc': utc(), 'retry_errors': errors,
    }


def run_phase(items, workers, label):
    phase_start = time.monotonic()
    phase_start_received = RECEIVED
    last_report = phase_start
    pending = {}
    with cf.ThreadPoolExecutor(max_workers=workers) as pool:
        for item in items:
            pending[pool.submit(download_chunk, item)] = item
        while pending:
            done, _ = cf.wait(pending, timeout=10, return_when=cf.FIRST_COMPLETED)
            for future in done:
                item = pending.pop(future)
                try:
                    result = future.result()
                except Exception:
                    STOP.set()
                    for other in pending:
                        other.cancel()
                    raise
                state['chunks'][str(item[0])] = result
                save_manifest()
            now = time.monotonic()
            if now - last_report >= 30 or not pending:
                valid = PREFIX + sum(c['length'] for c in state['chunks'].values())
                emit('progress', phase=label, completed_chunks=len(state['chunks']),
                     verified_bytes=valid, transfer_bytes_this_run=RECEIVED,
                     expected_bytes=SIZE,
                     elapsed_seconds=round(now - START, 1),
                     phase_MB_per_second=round((RECEIVED - phase_start_received) / (now - phase_start) / 1e6, 3))
                last_report = now
    return (RECEIVED - phase_start_received) / (time.monotonic() - phase_start) / 1e6


if FINAL.exists():
    if FINAL.stat().st_size != SIZE or file_hash(FINAL, algorithm='md5') != EXPECTED_MD5:
        raise RuntimeError('Existing final RDS failed validation')
    print('Existing final RDS has verified official MD5', flush=True)
    raise SystemExit(0)

if MANIFEST.exists():
    state = json.loads(MANIFEST.read_text(encoding='utf8'))
    if state['source_url'] != URL or state['expected_bytes'] != SIZE:
        raise RuntimeError('Existing range manifest mismatch')
    if file_hash(PART, 0, PREFIX) != state['prefix_sha256']:
        raise RuntimeError('Original prefix hash mismatch')
    for chunk in state['chunks'].values():
        if file_hash(PART, chunk['offset'], chunk['length']) != chunk['sha256']:
            raise RuntimeError('Previously completed range hash mismatch')
else:
    if PART.stat().st_size != PREFIX:
        raise RuntimeError('Expected contiguous 13,631,488-byte prefix')
    state = {'source_url': URL, 'expected_bytes': SIZE, 'official_md5': EXPECTED_MD5,
             'prefix_bytes': PREFIX, 'prefix_sha256': file_hash(PART),
             'started_utc': utc(), 'pid': os.getpid(), 'max_connections': MAX_WORKERS,
             'chunk_bytes': CHUNK, 'chunks': {}, 'status': 'downloading'}
    save_manifest()
    with PART.open('r+b') as f:
        f.truncate(SIZE)

items = [(i, offset, min(CHUNK, SIZE - offset))
         for i, offset in enumerate(range(PREFIX, SIZE, CHUNK))
         if str(i) not in state['chunks']]
emit('started', pid=os.getpid(), pending_chunks=len(items), max_connections=MAX_WORKERS,
     original_prefix_bytes=PREFIX, allocated_partial_bytes=PART.stat().st_size,
     note='Allocated size does not imply downloaded completeness; use verified chunks.')
try:
    if items:
        test_speed = run_phase(items[:4], min(4, len(items)), 'initial_four_ranges')
        emit('first_four_completed', aggregate_MB_per_second=round(test_speed, 3))
        if test_speed < 0.3:
            raise RuntimeError('Initial four-range aggregate speed below 0.3MB/s practical limit')
        if len(items) > 4:
            run_phase(items[4:], MAX_WORKERS, 'remaining_eight_workers')
    state['status'] = 'all ranges complete; verifying official MD5'
    save_manifest()
    emit('verifying_final_md5')
    actual_md5 = file_hash(PART, algorithm='md5')
    state['actual_md5'] = actual_md5
    if actual_md5 != EXPECTED_MD5:
        raise RuntimeError('Final official MD5 mismatch; incomplete file retained')
    state['actual_sha256'] = file_hash(PART)
    PART.rename(FINAL)
    state.update(status='complete; official MD5 verified', completed_utc=utc(), final_path=str(FINAL))
    save_manifest()
    provenance = json.loads(PROVENANCE.read_text(encoding='utf8'))
    provenance.update(status=state['status'], actual_bytes=SIZE, actual_md5=actual_md5,
                      actual_sha256=state['actual_sha256'], official_md5_verified=True,
                      final_path=str(FINAL), completed_utc=utc(), range_manifest=str(MANIFEST))
    PROVENANCE.write_text(json.dumps(provenance, indent=2), encoding='utf8')
    emit('complete', final_path=str(FINAL), bytes=SIZE, md5=actual_md5)
except BaseException as exc:
    STOP.set()
    state.update(status='interrupted or failed', error=repr(exc), stopped_utc=utc())
    save_manifest()
    emit('failed', error=repr(exc))
    raise

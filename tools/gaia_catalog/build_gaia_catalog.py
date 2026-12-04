#!/usr/bin/env python3
"""
build_gaia_catalog.py - Build a local Gaia DR3 star catalog for ITALOccultCalc.

Downloads the Gaia DR3 `gaia_source` static files from the ESA CDN, filters
sources down to a limiting G magnitude, and produces a compact binary catalog
organized in HEALPix (NESTED, level 3 / nside=8) tiles.

Design goals
------------
* Small zones: each ESA source file is an independent unit of work.
* Resumable: a per-file manifest records what has been completed; restarting
  the same command continues where it left off (no duplicate records).
* Progress: `progress.json` and a plain log are updated after every file, and
  `--status` prints a human-readable summary.

Workflow (two phases)
---------------------
1. `download` (the long, resumable phase)
      curl <file>.csv.gz | pigz -dc  ->  filter (G <= mag_limit)  ->  chunks/<file>.bin
   One binary chunk per ESA source file. Records are written in source_id order.
2. `merge`
      Rebuilds tiles/ from all completed chunks. Tiles are 64-byte fixed-width
      records grouped by HEALPix level-3 pixel (tile = source_id >> 53).
   Merge is fast (few minutes) and idempotent: re-running it restarts cleanly.

Binary record layout (64 bytes, little-endian)
----------------------------------------------
    struct.pack("<qddfffffffffi",
        source_id, ra_deg, dec_deg,
        parallax_mas, pmra_mas_yr, pmdec_mas_yr,
        radial_velocity_kms, phot_g_mean_mag,
        phot_bp_mean_mag, phot_rp_mean_mag,
        ruwe, astrometric_excess_noise, astrometric_n_good_obs_al)
"""

import argparse
import json
import os
import struct
import subprocess
import sys
import time
from multiprocessing import Pool

CDN_BASE = "https://cdn.gea.esac.esa.int/"
# Record format: source_id, ra, dec, then 9 floats + 1 int32 = 64 bytes.
REC_FMT = "<qddfffffffffi"
REC_SIZE = struct.calcsize(REC_FMT)

# 0-based column indices in a gaia_source CSV data row (ECSV, comma separated).
COL = {
    "source_id": 2,
    "ra": 5,
    "dec": 7,
    "parallax": 9,
    "pmra": 13,
    "pmdec": 15,
    "n_good_obs": 29,
    "excess_noise": 33,
    "ruwe": 55,
    "g_mag": 69,
    "bp_mag": 74,
    "rp_mag": 79,
    "rv": 89,
}
MAX_COL = max(COL.values())  # 89 -> we split with maxsplit=MAX_COL+1


def _float(tok, nan=float("nan")):
    if tok is None or tok == b"":
        return nan
    try:
        return float(tok)
    except ValueError:
        return nan


def _int(tok):
    if tok is None or tok == b"":
        return 0
    try:
        return int(tok)
    except ValueError:
        return 0


def pack_record(fields):
    """Pack the 13 needed columns of one row into a 64-byte record."""
    return struct.pack(
        REC_FMT,
        _int(fields[COL["source_id"]]),
        _float(fields[COL["ra"]]),
        _float(fields[COL["dec"]]),
        _float(fields[COL["parallax"]]),
        _float(fields[COL["pmra"]]),
        _float(fields[COL["pmdec"]]),
        _float(fields[COL["rv"]]),
        _float(fields[COL["g_mag"]]),
        _float(fields[COL["bp_mag"]]),
        _float(fields[COL["rp_mag"]]),
        _float(fields[COL["ruwe"]]),
        _float(fields[COL["excess_noise"]]),
        _int(fields[COL["n_good_obs"]]),
    )


def process_file(args):
    """Download, filter and pack one ESA source file. Runs in a worker process."""
    data_dir, key, mag_limit = args
    url = CDN_BASE + key
    chunk_dir = os.path.join(data_dir, "chunks")
    os.makedirs(chunk_dir, exist_ok=True)
    final = os.path.join(chunk_dir, os.path.basename(key).replace(".csv.gz", ".bin"))
    tmp = final + ".tmp"

    curl = subprocess.Popen(
        ["curl", "-sS", "--retry", "4", "--retry-delay", "3", "--retry-all-errors",
         "--connect-timeout", "30", "--max-time", "1800", "-L", url],
        stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
    )
    pigz = subprocess.Popen(
        ["pigz", "-dc"], stdin=curl.stdout, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
    )
    curl.stdout.close()

    n_kept = 0
    buf = bytearray()
    try:
        with open(tmp, "wb") as out:
            for raw in pigz.stdout:
                line = raw.rstrip(b"\r\n")
                if not line or line[:1] == b"#":
                    continue
                # Split only the columns we need (0..89); field 90+ is discarded.
                fields = line.split(b",", MAX_COL + 1)
                if len(fields) <= MAX_COL:
                    continue
                g = _float(fields[COL["g_mag"]])
                if g != g or g > mag_limit:  # NaN or too faint
                    continue
                if fields[COL["source_id"]] == b"":
                    continue
                buf += pack_record(fields)
                n_kept += 1
                if len(buf) >= 6 * 1024 * 1024:
                    out.write(buf)
                    buf.clear()
            if buf:
                out.write(buf)
                buf.clear()
            out.flush()
            os.fsync(out.fileno())
    except Exception:
        try:
            os.remove(tmp)
        except OSError:
            pass
        raise
    finally:
        pigz.wait()
        curl.wait()

    os.replace(tmp, final)
    return key, n_kept, os.path.getsize(final)


def load_plan(plan_path):
    plan = []
    with open(plan_path, "r") as f:
        f.readline()  # header
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5:
                continue
            plan.append({
                "key": parts[1],
                "pixel_start": int(parts[2]),
                "pixel_end": int(parts[3]),
                "ecl_lat_rad": float(parts[4]),
            })
    return plan


def load_manifest(manifest_path):
    status = {}
    if os.path.exists(manifest_path):
        with open(manifest_path, "r") as f:
            for line in f:
                if line.startswith("key\t") or not line.strip():
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 2:
                    continue
                if len(parts) >= 4:
                    status[parts[0]] = {"status": parts[1], "n_kept": parts[2], "chunk_bytes": parts[3]}
                else:
                    status[parts[0]] = {"status": parts[1]}
    return status


def save_manifest(manifest_path, status):
    tmp = manifest_path + ".tmp"
    with open(tmp, "w") as f:
        f.write("key\tstatus\tn_kept\tchunk_bytes\n")
        for key in sorted(status):
            row = status[key]
            st = row.get("status", "") if isinstance(row, dict) else row
            n = row.get("n_kept", "") if isinstance(row, dict) else ""
            b = row.get("chunk_bytes", "") if isinstance(row, dict) else ""
            f.write(f"{key}\t{st}\t{n}\t{b}\n")
    os.replace(tmp, manifest_path)


def write_progress(progress_path, info):
    tmp = progress_path + ".tmp"
    with open(tmp, "w") as f:
        json.dump(info, f, indent=2)
    os.replace(tmp, progress_path)


def cmd_download(args):
    data_dir = args.data_dir
    os.makedirs(os.path.join(data_dir, "chunks"), exist_ok=True)
    plan = load_plan(args.plan)
    manifest_path = os.path.join(data_dir, "manifest.tsv")
    progress_path = os.path.join(data_dir, "progress.json")
    log_path = os.path.join(data_dir, "download.log")

    status = load_manifest(manifest_path)
    # Clean leftover temp files from a previous interrupted run.
    chunk_dir = os.path.join(data_dir, "chunks")
    if os.path.isdir(chunk_dir):
        for name in os.listdir(chunk_dir):
            if name.endswith(".tmp"):
                try:
                    os.remove(os.path.join(chunk_dir, name))
                except OSError:
                    pass

    def is_done(v):
        if isinstance(v, dict):
            return v.get("status") == "done"
        return v == "done"

    done_keys = {k for k, v in status.items() if is_done(v)}
    pending = [p for p in plan if p["key"] not in done_keys]

    total = len(plan)
    already = len(done_keys)
    total_sources = 0
    for k in done_keys:
        v = status.get(k)
        if isinstance(v, dict):
            try:
                total_sources += int(v.get("n_kept", 0) or 0)
            except ValueError:
                pass
    started_at = time.time()
    info = {
        "phase": "download",
        "total_files": total,
        "done_files": already,
        "pending_files": len(pending),
        "total_sources": int(total_sources),
        "started_at": started_at,
        "last_update": started_at,
        "current_key": None,
        "eta_s": None,
    }
    write_progress(progress_path, info)

    logf = open(log_path, "a")
    logf.write(f"# start {time.strftime('%Y-%m-%d %H:%M:%S')} pending={len(pending)} done={already}\n")
    logf.flush()

    if not pending:
        print("All files already downloaded.")
        logf.close()
        return

    workers = max(1, args.workers)
    tasks = [(data_dir, p["key"], args.mag_limit) for p in pending]
    done_in_run = 0

    if workers == 1:
        results = map(process_file, tasks)
        pool = None
    else:
        pool = Pool(workers)
        results = pool.imap_unordered(process_file, tasks, chunksize=1)

    try:
        for key, n_kept, chunk_bytes in results:
            status[key] = {"status": "done", "n_kept": n_kept, "chunk_bytes": chunk_bytes}
            save_manifest(manifest_path, status)
            total_sources += n_kept
            done_in_run += 1
            elapsed = time.time() - started_at
            rate = done_in_run / elapsed if elapsed > 0 else 0.0
            remaining = len(pending) - done_in_run
            eta_s = remaining / rate if rate > 0 else None
            info.update({
                "done_files": already + done_in_run,
                "pending_files": remaining,
                "total_sources": int(total_sources),
                "last_update": time.time(),
                "current_key": key,
                "eta_s": eta_s,
            })
            write_progress(progress_path, info)
            logf.write(f"OK\t{key}\t{n_kept}\t{chunk_bytes}\n")
            logf.flush()
            print(f"[{already + done_in_run}/{total}] {os.path.basename(key)}: {n_kept} stars kept")
    finally:
        if pool is not None:
            pool.terminate()
            pool.join()
        logf.close()

    print("Download phase complete.")


def load_tile_centers(data_dir):
    """Load tile centers (tile, ra_deg, dec_deg). Ships next to the script."""
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "tile_centers.tsv")
    centers = {}
    if not os.path.exists(path):
        return centers
    with open(path, "r") as f:
        f.readline()
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 3:
                centers[int(parts[0])] = (float(parts[1]), float(parts[2]))
    return centers


def cmd_merge(args):
    data_dir = args.data_dir
    chunk_dir = os.path.join(data_dir, "chunks")
    tile_dir = os.path.join(data_dir, "tiles")
    os.makedirs(tile_dir, exist_ok=True)
    plan = load_plan(args.plan)
    manifest = load_manifest(os.path.join(data_dir, "manifest.tsv"))
    tile_centers = load_tile_centers(data_dir)

    def is_done(v):
        if isinstance(v, dict):
            return v.get("status") == "done"
        return v == "done"

    done = {p["key"] for p in plan if is_done(manifest.get(p["key"]))}
    ordered = sorted(plan, key=lambda p: p["pixel_start"])

    # Clean slate: rebuild all tiles from scratch (idempotent).
    for name in os.listdir(tile_dir):
        os.remove(os.path.join(tile_dir, name))

    tiles = {}
    tile_stats = {}
    total_records = 0
    for p in ordered:
        key = p["key"]
        if key not in done:
            continue
        chunk_path = os.path.join(chunk_dir, os.path.basename(key).replace(".csv.gz", ".bin"))
        if not os.path.exists(chunk_path):
            continue
        with open(chunk_path, "rb") as f:
            while True:
                rec = f.read(REC_SIZE)
                if len(rec) < REC_SIZE:
                    break
                src_id = struct.unpack_from("<q", rec, 0)[0]
                tile = src_id >> 53
                if tile < 0 or tile >= 768:
                    continue
                if tile not in tiles:
                    tiles[tile] = open(os.path.join(tile_dir, f"tile_{tile:03d}.bin"), "ab")
                    tile_stats[tile] = [0, 99.0, -99.0]
                tiles[tile].write(rec)
                total_records += 1
                # record layout: q(8) d(8) d(8) f(4)x9 i(4) -> g_mag at offset 40
                g = struct.unpack_from("<f", rec, 40)[0]
                s = tile_stats[tile]
                s[0] += 1
                if g < s[1]:
                    s[1] = g
                if g > s[2]:
                    s[2] = g

    for tf in tiles.values():
        tf.flush()
        os.fsync(tf.fileno())
        tf.close()

    tile_radius_deg = 10.0  # conservative angular radius covering a level-3 tile
    tiles_meta = []
    for t, s in sorted(tile_stats.items()):
        ra_c, dec_c = tile_centers.get(t, (0.0, 0.0))
        tiles_meta.append({
            "tile": t,
            "file": f"tiles/tile_{t:03d}.bin",
            "n_records": s[0],
            "g_min": s[1],
            "g_max": s[2],
            "ra_center_deg": ra_c,
            "dec_center_deg": dec_c,
            "radius_deg": tile_radius_deg,
        })

    index = {
        "format_version": 1,
        "record_bytes": REC_SIZE,
        "record_format": REC_FMT,
        "tile_scheme": "HEALPix NESTED level 3 (nside=8), tile = source_id >> 53",
        "mag_limit": args.mag_limit,
        "n_tiles": len(tiles),
        "total_records": total_records,
        "tiles": tiles_meta,
    }
    with open(os.path.join(data_dir, "catalog.json"), "w") as f:
        json.dump(index, f, indent=2)

    # Machine-readable TSV index for the C++ reader (no JSON dependency).
    with open(os.path.join(data_dir, "catalog.index"), "w") as f:
        f.write("tile\tfile\tn_records\tg_min\tg_max\tra_center_deg\tdec_center_deg\tradius_deg\n")
        for t, s in sorted(tile_stats.items()):
            ra_c, dec_c = tile_centers.get(t, (0.0, 0.0))
            f.write(f"{t}\ttiles/tile_{t:03d}.bin\t{s[0]}\t{s[1]:.6f}\t{s[2]:.6f}\t"
                    f"{ra_c:.6f}\t{dec_c:.6f}\t{tile_radius_deg:.6f}\n")

    print(f"Merge complete: {len(tiles)} tiles, {total_records} records.")


def cmd_status(args):
    data_dir = args.data_dir
    progress_path = os.path.join(data_dir, "progress.json")
    manifest_path = os.path.join(data_dir, "manifest.tsv")
    if os.path.exists(progress_path):
        with open(progress_path) as f:
            info = json.load(f)
        print("=== Gaia catalog build progress ===")
        if info.get("phase") == "download":
            print(f"  Phase:       download")
            print(f"  Files:       {info.get('done_files')}/{info.get('total_files')} done")
            print(f"  Sources:     {info.get('total_sources')}")
            print(f"  Current:     {info.get('current_key')}")
            eta = info.get("eta_s")
            if eta is not None:
                print(f"  ETA:         {eta/3600:.1f} h")
            lu = info.get("last_update", 0)
            if lu:
                print(f"  Last update: {time.strftime('%H:%M:%S', time.localtime(lu))}")
    else:
        print("No progress yet.")
    if os.path.exists(os.path.join(data_dir, "catalog.json")):
        with open(os.path.join(data_dir, "catalog.json")) as f:
            idx = json.load(f)
        print(f"  Catalog:     {idx.get('n_tiles')} tiles, {idx.get('total_records')} records")
    if os.path.exists(manifest_path):
        status = load_manifest(manifest_path)
        done = sum(1 for v in status.values() if (isinstance(v, dict) and v.get("status") == "done") or v == "done")
        print(f"  Manifest:    {done}/{len(status)} files done")


def main():
    ap = argparse.ArgumentParser(description="Build local Gaia DR3 catalog")
    ap.add_argument("--data-dir", default="/home/michele/gaia")
    ap.add_argument("--plan", default=None, help="plan file (default: <data-dir>/gaia_plan.tsv)")
    ap.add_argument("--mag-limit", type=float, default=16.0)
    ap.add_argument("--workers", type=int, default=2)
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("download")
    sub.add_parser("merge")
    sub.add_parser("status")
    args = ap.parse_args()

    if args.plan is None:
        args.plan = os.path.join(args.data_dir, "gaia_plan.tsv")
    if not os.path.exists(args.plan):
        script_plan = os.path.join(os.path.dirname(os.path.abspath(__file__)), "gaia_plan.tsv")
        if os.path.exists(script_plan):
            args.plan = script_plan
        else:
            sys.exit(f"Plan file not found: {args.plan}")

    if args.cmd == "download":
        cmd_download(args)
    elif args.cmd == "merge":
        cmd_merge(args)
    elif args.cmd == "status":
        cmd_status(args)


if __name__ == "__main__":
    main()

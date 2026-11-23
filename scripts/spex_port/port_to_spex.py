#!/usr/bin/env python3
"""Convert OGIP spectra (PN/RGS) into SPEX .spo/.res files.

This script produces ungrouped SPEX files, as grouping is handled internally
within SPEX via batch commands (e.g., 'obin').

Examples:
    python scripts/spex_port/port_to_spex.py pn --obsid 0865600201 --interval Full
    python scripts/spex_port/port_to_spex.py rgs --obsid 0865600201 --interval Full
"""

from __future__ import annotations

import argparse
import json
import sys
from dataclasses import dataclass, asdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterable, Optional, Any, Union
import subprocess
import shutil


@dataclass(frozen=True)
class PnDataset:
    spec: Path
    bkg: Path
    rmf: Path
    arf: Path
    region: int = 1
    sector: int = 1


@dataclass(frozen=True)
class RgsDataset:
    instrument: int
    order: int
    spec: Path
    bkg: Path
    rmf: Path
    region: int = 1
    sector: int = 1


def _first_existing(candidates: Iterable[Path]) -> Optional[Path]:
    for p in candidates:
        if p.is_file():
            return p
    return None


def _name_index(directory: Path) -> dict[str, Path]:
    return {p.name.lower(): p for p in directory.iterdir() if p.is_file()}


def _first_name_match(directory: Path, candidate_names: Iterable[str]) -> Optional[Path]:
    index = _name_index(directory)
    for name in candidate_names:
        match = index.get(name.lower())
        if match is not None:
            return match
    return None


def _find_interval_dir(rgs_root: Path, interval: str) -> Path:
    candidates = [
        rgs_root / "time_intervals" / interval,
        rgs_root / "flux_resolved" / interval,
        rgs_root / interval,
    ]
    for c in candidates:
        if c.is_dir():
            return c
    raise FileNotFoundError(
        f"Could not find an RGS interval directory for '{interval}'. Tried: "
        + ", ".join(str(c) for c in candidates)
    )


def resolve_pn_dataset(products_root: Path, obsid: str, interval: str) -> PnDataset:
    pn_spec_dir = products_root / obsid / "pn" / "spec"
    flux_dir = pn_spec_dir / "flux_resolved"

    if interval == "Full":
        spec_names = ["pn_source_spectrum.fits", "pn_source_spectrum.pha"]
        bkg_names = ["pn_bkg_spectrum.fits"]
        rmf_names = ["pn_rmf.rmf"]
        arf_names = ["pn_arf.arf"]
    else:
        spec_names = [f"pn_source_{interval}.fits", f"pn_source_{interval}.pha"]
        bkg_names = [f"pn_bkg_{interval}.fits"]
        rmf_names = [f"pn_rmf_{interval}.rmf", "pn_rmf.rmf"]
        arf_names = [f"pn_arf_{interval}.arf", "pn_arf.arf"]

    def _get_path(names: list[str]) -> Optional[Path]:
        c = []
        for n in names:
            c.extend([pn_spec_dir / n, flux_dir / n])
        return _first_existing(c)

    spec, bkg, rmf, arf = _get_path(spec_names), _get_path(bkg_names), _get_path(rmf_names), _get_path(arf_names)

    missing = [k for k, v in {"spec": spec, "bkg": bkg, "rmf": rmf, "arf": arf}.items() if v is None]
    if missing:
        raise FileNotFoundError(f"Missing PN files for interval={interval!r}: {', '.join(missing)}")

    return PnDataset(spec=spec, bkg=bkg, rmf=rmf, arf=arf, region=1, sector=1)


def resolve_rgs_datasets(products_root: Path, obsid: str, interval: str,
                         orders: tuple[int, ...] = (1, 2), bkg_kind: str = "local") -> list[RgsDataset]:
    """bkg_kind: 'local' = rgsproc BGSPEC (rgs{i}_bkg_o{n}_*), 'smooth' = smoothed local background
    from scripts/smooth_rgs_bkg.py (rgs{i}_bkgsm_o{n}_*; noise-free, hot-pixel spikes excluded)."""
    if bkg_kind not in ("local", "smooth"):
        raise ValueError("bkg_kind must be 'local' or 'smooth'")
    bkg_tag = "bkg" if bkg_kind == "local" else "bkgsm"
    rgs_root = products_root / obsid / "rgs"
    interval_dir = _find_interval_dir(rgs_root, interval)

    out: list[RgsDataset] = []
    for inst in (1, 2):
        for order in orders:
            prefix = f"rgs{inst}_src_o{order}_{interval}"
            spec = _first_name_match(interval_dir, [f"{prefix}.fits", f"{prefix}.pha"])
            bkg = _first_name_match(interval_dir, [f"rgs{inst}_{bkg_tag}_o{order}_{interval}.fits"])
            rmf = _first_name_match(interval_dir, [f"rgs{inst}_o{order}_{interval}.rmf"])

            if spec and bkg and rmf:
                # All in Sector 1, regions numbered sequentially
                region_id = (inst - 1) * len(orders) + orders.index(order) + 1
                out.append(RgsDataset(
                    instrument=inst, order=order, spec=spec, bkg=bkg, rmf=rmf,
                    region=region_id, sector=1
                ))

    if not out:
        raise FileNotFoundError(f"No complete RGS datasets found in {interval_dir} for interval={interval!r}.")
    return out





def convert_with_trafo(
    instrument: str, 
    datasets: list[Union[PnDataset, RgsDataset]], 
    out_base: Path, 
    overwrite: bool
) -> tuple[Path, Path]:
    import pexpect

    spo_path = out_base.with_suffix(".spo")
    res_path = out_base.with_suffix(".res")

    if not overwrite and (spo_path.exists() or res_path.exists()):
        print(f"Skipping {out_base} (already exists). Use --overwrite to replace.")
        return spo_path, res_path

    if spo_path.exists(): spo_path.unlink()
    if res_path.exists(): res_path.unlink()

    print(f"Converting {len(datasets)} dataset(s) for {instrument.upper()} using trafo...")

    # Run trafo in the directory of the first dataset to avoid path length issues
    work_dir = datasets[0].spec.parent
    
    # We will pass absolute path for the output base
    out_base_abs = out_base.resolve()

    child = pexpect.spawn("trafo", cwd=str(work_dir), encoding="utf-8", timeout=30)
    
    child.expect("Enter the type:")
    child.sendline("1")
    
    child.expect("Enter the number of spectra you want to transform:")
    child.sendline(str(len(datasets)))
    
    child.expect("Enter the maximum number of response groups.*:")
    child.sendline("100000")
    
    # If transforming multiple spectra (e.g. order 1 and 2), trafo asks for sectors
    idx = child.expect(["Enter the number of sectors you want to create:", "Enter your preferred option.*:"])
    if idx == 0:
        child.sendline("1")
        idx2 = child.expect(["Enter the sector and region number:", "Enter your preferred option.*:"])
        if idx2 == 0:
            child.sendline("1 1")
            child.expect("Enter your preferred option.*:")
    child.sendline("1")
    
    child.expect(r"calculate the response derivatives.*:")
    child.sendline("n")
    
    for i, d in enumerate(datasets):
        print(f"  Mapping {d.spec.name} via trafo...")
        
        idx = child.expect([
            "Enter the sector and region number:", 
            "Enter filename spectrum to be read:",
            r"Enter your preferred option \(1,2,3\):"
        ])
        if idx == 2:
            child.sendline("1")
            idx = child.expect(["Enter the sector and region number:", "Enter filename spectrum to be read:"])
            
        if idx == 0:
            child.sendline(f"{d.sector} {d.region}")
            idx2 = child.expect(["Enter filename spectrum to be read:", r"Enter your preferred option \(1,2,3\):"])
            if idx2 == 1:
                child.sendline("1")
                idx3 = child.expect(["Enter filename spectrum to be read:", r"calculate the response derivatives.*:"])
                if idx3 == 1:
                    child.sendline("n")
                    child.expect("Enter filename spectrum to be read:")
            
        child.sendline(d.spec.name)
        
        idx = child.expect(["Enter filename background spectrum to be read:", r"Read nevertheless a background file\?.*:"])
        if idx == 1:
            child.sendline("y")
            child.expect("Enter filename background spectrum to be read:")
        child.sendline(d.bkg.name)
        
        idx = child.expect(["Shall we use these quality flags to ignore bad channels.*:", "Enter filename response matrix to be read:", r"Read nevertheless a response.*:"])
        if idx == 0:
            child.sendline("y")
            idx = child.expect(["Enter filename response matrix to be read:", r"Read nevertheless a response.*:"])
            
        if idx == 1:
            child.sendline("y")
            child.expect("Enter filename response matrix to be read:")
        child.sendline(d.rmf.name)
        
        idx = child.expect([
            r"Enter shift to response array.*:",
            "Enter filename effective area to be read:",
            "Enter filename arf-file to be read:",
            r"Read nevertheless an effective area file\?.*:"
        ])
        if idx == 0:
            child.sendline("1")
            idx = child.expect([
                "Enter filename effective area to be read:",
                "Enter filename arf-file to be read:",
                r"Read nevertheless an effective area file\?.*:"
            ])
            # idx is now 0, 1, or 2
            if idx == 2:
                idx = 1 # Map back to 1 for the logic below
            else:
                idx = 0 # Map 0 and 1 to 0
        else:
            # idx was 1, 2, or 3
            if idx == 3:
                idx = 1
            else:
                idx = 0
            
        if idx == 1:
            if hasattr(d, "arf") and d.arf:
                child.sendline("y")
                child.expect(["Enter filename effective area to be read:", "Enter filename arf-file to be read:"])
                child.sendline(d.arf.name)
            else:
                child.sendline("n")
        else:
            if hasattr(d, "arf") and d.arf:
                child.sendline(d.arf.name)
            else:
                child.sendline("none")
                
        child.expect("Enter any shift in bins.*:")
        child.sendline("0")

    idx = child.expect([
        r"Enter your preferred option \(1,2,3\):",
        r"Enter filename spectrum to be saved.*:"
    ])
    if idx == 0:
        child.sendline("1")
        idx3 = child.expect([
            r"Enter filename spectrum to be saved.*:",
            r"calculate the response derivatives.*:"
        ])
        if idx3 == 1:
            child.sendline("n")
            child.expect(r"Enter filename spectrum to be saved.*:")
        
    child.sendline(str(out_base_abs))
    
    child.expect(r"Enter filename response to be saved.*:")
    child.sendline(str(out_base_abs))
    
    child.expect(pexpect.EOF)
    child.close()
    
    if child.exitstatus != 0:
        print(f"TRAFO failed with exit status {child.exitstatus}")
        print(child.before)
        
    return spo_path, res_path


def _default_pn_out_base(products_root: Path, obsid: str, interval: str) -> Path:
    return products_root / obsid / "pn" / "spex" / f"pn_{interval}_spex"


def _default_rgs_out_base(products_root: Path, obsid: str, interval: str) -> Path:
    return products_root / obsid / "rgs" / "spex" / f"rgs_{interval}_spex"


def _run_conversion(args: argparse.Namespace) -> int:
    products_root = Path(args.products_root).expanduser().resolve()
    
    # Resolve input datasets
    if args.instrument == "pn":
        datasets = [resolve_pn_dataset(products_root, args.obsid, args.interval)]
        default_out = _default_pn_out_base(products_root, args.obsid, args.interval)
    else:
        orders = tuple(int(o) for o in getattr(args, 'orders', '1,2').split(','))
        datasets = resolve_rgs_datasets(products_root, args.obsid, args.interval, orders=orders,
                                        bkg_kind=getattr(args, "rgs_bkg", "local"))
        default_out = _default_rgs_out_base(products_root, args.obsid, args.interval)

    out_base = Path(args.out_base).expanduser().resolve() if args.out_base else default_out

    multi_sector = getattr(args, 'multi_sector', False) and args.instrument == "rgs"

    manifest = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "instrument": args.instrument,
        "obsid": args.obsid,
        "interval": args.interval,
        "multi_sector": multi_sector,
        "rgs_bkg": getattr(args, "rgs_bkg", None) if args.instrument == "rgs" else None,
        "datasets": [{k: str(v) if isinstance(v, Path) else v for k, v in asdict(d).items()} for d in datasets],
        "out_base": str(out_base),
    }

    if args.dry_run:
        print(json.dumps(manifest, indent=2))
        return 0

    out_base.parent.mkdir(parents=True, exist_ok=True)

    if multi_sector:
        # Write separate files per RGS instrument for multi-sector loading
        # SPEX creates sectors from separate `data` commands
        outputs = {}
        for inst_id in (1, 2):
            inst_datasets = [d for d in datasets if d.instrument == inst_id]
            if not inst_datasets:
                continue
            # Renumber regions sequentially within each instrument file (1, 2, ...)
            renumbered = []
            for i, d in enumerate(inst_datasets, start=1):
                renumbered.append(RgsDataset(
                    instrument=d.instrument, order=d.order,
                    spec=d.spec, bkg=d.bkg, rmf=d.rmf,
                    region=i, sector=inst_id
                ))
            inst_out = out_base.parent / f"rgs{inst_id}_{args.interval}_spex"
            spo, res = convert_with_trafo(args.instrument, renumbered, inst_out, args.overwrite)
            outputs[f"rgs{inst_id}"] = {"spo": str(spo), "res": str(res)}
        manifest["outputs"] = outputs
    else:
        spo, res = convert_with_trafo(args.instrument, datasets, out_base, args.overwrite)
        manifest["outputs"] = {"spo": str(spo), "res": str(res)}

    manifest_path = out_base.with_suffix(".manifest.json")
    manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")

    if multi_sector:
        for k, v in manifest["outputs"].items():
            print(f"Wrote: {v['spo']}\nWrote: {v['res']}")
    else:
        print(f"Wrote: {manifest['outputs']['spo']}\nWrote: {manifest['outputs']['res']}")
    print(f"Wrote: {manifest_path}")
    return 0


def main(argv: Optional[list[str]] = None) -> int:
    p = argparse.ArgumentParser(description="Port OGIP PN/RGS products to SPEX .spo/.res")
    sub = p.add_subparsers(dest="instrument", required=True)

    for instr in ["pn", "rgs"]:
        sp = sub.add_parser(instr, help=f"Convert {instr.upper()} OGIP data to ungrouped SPEX files")
        sp.add_argument("--products-root", default="products", help="Path to products root")
        sp.add_argument("--obsid", required=True)
        sp.add_argument("--interval", required=True, help="Interval name (e.g. Full, Dipping)")
        sp.add_argument("--out-base", help="Output base path (without extension)")
        sp.add_argument("--dry-run", action="store_true", help="Print paths without converting")
        sp.add_argument("--overwrite", action="store_true", help="Overwrite existing .spo/.res files")
        sp.add_argument("--backend", choices=["trafo"], default="trafo", 
                        help="Conversion engine to use (default: trafo)")
        if instr == "rgs":
            sp.add_argument("--multi-sector", action="store_true", default=True,
                            help="Place RGS1 in Sector 1 and RGS2 in Sector 2 (for cross-calibration, default: True)")
            sp.add_argument("--no-multi-sector", action="store_false", dest="multi_sector",
                            help="Disable multi-sector conversion (merge RGS1 and RGS2 into a single sector)")
            sp.add_argument("--rgs-bkg", choices=["local", "smooth"], default="smooth",
                            help="RGS background: 'smooth' (default; smoothed local background from "
                                 "scripts/smooth_rgs_bkg.py) or 'local' (raw rgsproc BGSPEC)")
            sp.add_argument("--orders", default="1",
                            help="Comma-separated RGS orders to include (default: 1)")

    args = p.parse_args(argv)
    try:
        return _run_conversion(args)
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())

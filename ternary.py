#!/usr/bin/env python3
"""Ternary triage for one pair of structures, without the interaction network.

Takes two ligand-bound structures - PDB ids, your own files, or a mix - measures how
buried each ligand is, finds the exit vectors, and scans rigid-body poses in which the
two ligands point at each other, reporting clashes and contacts.

  python ternary.py 3MXF 4W9H                       # two PDB entries
  python ternary.py my_target.pdb 4W9H --ligand-a LIG
  python ternary.py 8VSO,8JNB 9GIO                  # try alternates, keep the best
  python ternary.py docked.cif e3.pdb --chains-a A B --linkers 6 10 14

This is geometric triage, NOT a ternary-complex prediction: it says whether a linker
could span the two ligands without the proteins overlapping. See the README, and
validation/benchmark_5t35.py for how far that can be trusted.
"""
import argparse
import sys
from pathlib import Path

import pandas as pd

from ppi import geometry


def parse(argv=None):
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("structure_a", help="PDB id or file; comma-separated to try alternates")
    p.add_argument("structure_b", help="the partner: PDB id or file (E3 ligase, second target...)")
    p.add_argument("--ligand-a", help="ligand residue name on side A (default: the largest "
                                      "non-additive one)")
    p.add_argument("--ligand-b", help="ligand residue name on side B")
    p.add_argument("--chains-a", nargs="*", metavar="CHAIN",
                   help="chains to keep on side A (default: those binding the ligand)")
    p.add_argument("--chains-b", nargs="*", metavar="CHAIN", help="chains to keep on side B")
    p.add_argument("--vectors", type=int, default=3,
                   help="exit vectors per ligand to try [3]")
    p.add_argument("--linkers", type=float, nargs="*", metavar="A",
                   help="attachment-point separations to scan, in angstrom "
                        f"[{' '.join(str(x) for x in geometry.LINKERS)}]")
    p.add_argument("--tilts", type=float, nargs="*", metavar="DEG",
                   help="tilt of the A->B axis away from A's exit vector [0 20 40]")
    p.add_argument("--azimuth", type=int, default=6, help="azimuth steps per tilt ring [6]")
    p.add_argument("--rot", type=int, default=24, help="spin angles per axis [24]")
    p.add_argument("--poses", type=int, default=5,
                   help="distinct arrangements to write as PDB files [5]")
    p.add_argument("--cluster", type=float, default=8.0,
                   help="how far apart two arrangements must be to count as different, "
                        "in angstrom [8]")
    p.add_argument("--workers", type=int, default=0,
                   help="processes for the scan; 0 = every core, 1 = no parallelism [0]")
    p.add_argument("--out", default="results/ternary", help="output folder [results/ternary]")
    p.add_argument("--tag", help="name for the output files [A_B]")
    return p.parse_args(argv)


def _sources(text):
    """'8VSO,8JNB' or a single id/path -> list of candidates to try."""
    return [s.strip() for s in str(text).split(",") if s.strip()]


def main(argv=None):
    args = parse(argv)
    a, b = _sources(args.structure_a), _sources(args.structure_b)
    out = Path(args.out)

    print(f"Side A: {', '.join(a)}    Side B: {', '.join(b)}")
    try:
        summary, vectors, poses = geometry.analyse_pair(
            a, b, ligand_a=args.ligand_a, ligand_b=args.ligand_b,
            chains_a=args.chains_a, chains_b=args.chains_b,
            n_vectors=args.vectors,
            linkers=tuple(args.linkers) if args.linkers else geometry.LINKERS,
            tilts=tuple(args.tilts) if args.tilts is not None else (0, 20, 40),
            n_azimuth=args.azimuth, n_rot=args.rot, cluster_cutoff=args.cluster,
            max_poses=args.poses, workers=args.workers, out_dir=out, tag=args.tag or "")
    except Exception as exc:                                        # noqa: BLE001
        sys.exit(f"Could not analyse this pair: {exc}")

    # name the files after the structures actually used, not the first candidate offered
    tag = args.tag or f"{summary['pdb_a']}_{summary['pdb_b']}"
    out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame([summary]).to_csv(out / f"{tag}_summary.csv", index=False)
    vectors.to_csv(out / f"{tag}_exit_vectors.csv", index=False)
    poses.head(500).to_csv(out / f"{tag}_poses.csv", index=False)

    print(f"\nStructures tried")
    print(f"  A: {summary['structures_tried_a']}")
    print(f"  B: {summary['structures_tried_b']}")
    print(f"\nUsing {summary['pdb_a']} chain(s) {summary['chains_a']} ligand "
          f"{summary['ligand_a']}  +  {summary['pdb_b']} chain(s) {summary['chains_b']} "
          f"ligand {summary['ligand_b']}")
    print(f"  ligand burial       {summary['buried_fraction_a']:.0%} / "
          f"{summary['buried_fraction_b']:.0%}")
    print(f"  exposed atoms       {summary['n_exposed_atoms_a']} / "
          f"{summary['n_exposed_atoms_b']}")
    if summary["warning"]:
        print(f"  WARNING             {summary['warning']}")

    print(f"\nPose scan: {summary['n_poses']:,} poses, {summary['clash_free_pct']}% clash-free, "
          f"{summary['distinct_arrangements']} distinct arrangements")
    print(f"  linker lengths that give clash-free poses: "
          f"{summary['linkers_with_clash_free'] or 'none'} A")
    cols = ["atom_a", "atom_b", "linker_A", "tilt_deg", "spin_deg", "clashes", "contacts"]
    print("\nBest poses (fewest clashes, then most contacts):")
    print(poses.head(8)[cols].to_string(index=False))

    print(f"\nSaved to {out}/: {tag}_summary.csv, {tag}_exit_vectors.csv, {tag}_poses.csv, "
          f"{summary['pose_files']}")
    print("Open a pose in PyMOL to inspect it. Read the output as triage - whether a "
          "linker could\nspan these two ligands at all - not as a predicted complex.")
    return summary


if __name__ == "__main__":
    main()

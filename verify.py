"""Reproduce the six rows of the barycentric table for a given parameter triple."""
import argparse
from gale import verify_table, rational_minima


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for parameter in ("p", "q", "r"):
        parser.add_argument(parameter, type=int)
    args = parser.parse_args()
    dims = args.p, args.q, args.r
    if args.p < 2 or min(args.q, args.r) < 1:
        parser.error("Expected p >= 2 and q,r >= 1.")
    for row, sample in zip(verify_table(*dims), rational_minima(*dims)):
        family, count, bound, witness, vertex = row
        print(f"{family} ({count} labelled tetrahedra): {bound}")
        print(f"  lambda_{vertex} on {witness}, value at eps=1/10: {sample}")


if __name__ == "__main__":
    main()

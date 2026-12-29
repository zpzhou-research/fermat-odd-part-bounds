"""Check both modular computations. Run python3 -B verify.py."""

from points import run
from modules import check_z, check_x

if __name__ == "__main__":
    records = run()
    check_z()
    check_x(records)
    print("Finite claims verified")

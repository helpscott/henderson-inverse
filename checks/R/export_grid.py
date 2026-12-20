"""Write all grid observations and verified winners to grid.csv, using
certify_grid.py alone. Six-place density and pair integrals are for display.
Only write a rounded observation if its integer enclosure certifies it.
"""
import csv, sys
from pathlib import Path
from certify_grid import B, GRID, data, table, winners

def display(x):
    lower,upper=[(2*10**6*i+B)//(2*B) for i in x]
    assert lower==upper
    return f"{lower//10**6}.{lower%10**6:06d}"
def main(output):
    tables=[table(False),table(True)]
    header=[f"truth_v{i}" for i in range(1,5)]+["truth_t","rho"]+[f"k_bin_{i}" for i in range(1,5)]
    for tag in ("free_0","free_001","periodic_0","periodic_001"):
        header+=[f"{tag}_v{i}" for i in range(1,5)]+[tag+"_t",tag+"_gap_floor_1e10"]
    with output.open("w",encoding="utf8",newline="") as f:
        writer=csv.writer(f,lineterminator=chr(10))
        writer.writerow(header)
        for truth in GRID:
            rho,K=data(truth)
            row=[f"{x/4:.2f}" for x in truth]+["1.00",display(rho)]+[display(k) for k in K]
            for v in tables:
                for q,t,margin in winners(v,rho,K):
                    row+=[f"{x/4:.2f}" for x in (*q,t)]+[margin*10**10//(32000*B)]
            writer.writerow(row)
    print("Exported 625 certified grid winners for each of 4 settings.")
if __name__=="__main__":
    if not __debug__: raise RuntimeError("Assertions disabled")
    main(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("grid.csv"))

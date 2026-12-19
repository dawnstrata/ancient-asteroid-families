"""Build the merged working catalogue: proper elements (Nesvorny et al. 2024, Proper25 distribution)
+ diameters/albedos (JPL SBDB, mostly NEOWISE) + Gaia DR4 taxonomy + known-family membership.

Output: data/merged.parquet (one row per asteroid in the proper-element catalogue).
"""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
D = ROOT / "data"


def load_proper():
    cols = ["a", "da", "e", "de", "sini", "dsini", "g", "s", "H", "nopp", "desig", "id"]
    p = pd.read_csv(D / "proper25" / "proper_catalog24.dat", sep=r"\s+", names=cols, header=None,
                    dtype={"desig": str, "id": str}, engine="c")
    p["number"] = pd.to_numeric(p["id"], errors="coerce").astype("Int64")
    return p


def load_sbdb():
    s = pd.read_csv(D / "sbdb" / "sbdb_numbered_diam.csv")
    s["number"] = pd.to_numeric(s["pdes"], errors="coerce").astype("Int64")
    s = s.rename(columns={"diameter": "D", "albedo": "pV", "diameter_sigma": "sD", "H": "H_sbdb"})
    return s[["number", "D", "pV", "sD", "H_sbdb"]].dropna(subset=["number"])


def load_gaia_tax():
    f = D / "gaia" / "dr4_sso_source.csv"
    if not f.exists():
        return None
    g = pd.read_csv(f, usecols=["number_mp", "taxonomic_class", "n_spectra"])
    g = g.rename(columns={"number_mp": "number", "taxonomic_class": "gaia_tax", "n_spectra": "gaia_nspec"})
    g["number"] = g["number"].astype("Int64")
    return g[g["number"] > 0]


def load_families(unique=True):
    """Membership of the 335 Nesvorny families (Proper25/Membership); returns desig -> FIN."""
    mdir = D / "proper25" / "Membership"
    if not mdir.exists():
        return None
    ft = family_table()
    num2fin = {}
    for _, r in ft.iterrows():
        num2fin.setdefault(r["num"], r["fin"])
    rows = []
    for f in sorted(mdir.glob("*.fam*")):
        parts = f.stem.split("_")  # region_number_name.fam3
        fin = num2fin.get(parts[1]) if len(parts) > 1 else None
        if fin is None:
            print("no FIN for", f.name)
            continue
        try:
            m = pd.read_csv(f, sep=r"\s+", header=None, usecols=[7], names=["desig"], dtype=str)
        except Exception:
            continue
        m["fin"] = fin
        rows.append(m)
    if not rows:
        return None
    allm = pd.concat(rows)
    return allm.drop_duplicates("desig") if unique else allm


def family_table():
    """Parse list_of_families.txt (whitespace columns 1-13; free-text comment after)."""
    out = []
    for line in (D / "proper25" / "list_of_families.txt").read_text().splitlines():
        t = line.split()
        if len(t) < 13 or not t[0].isdigit():
            continue
        out.append(dict(fin=int(t[0]), num=t[1], name=t[2], vcut=float(t[3]), nmem=int(t[4]),
                        tax=t[5], pV=float(t[6]), Dpb=float(t[7]), Dlm=float(t[8]), C0=float(t[9]),
                        age=float(t[10]), sage=float(t[11]), src=t[12]))
    return pd.DataFrame(out)


def build(out=D / "merged.parquet"):
    p = load_proper()
    p = p.merge(load_sbdb(), on="number", how="left")
    g = load_gaia_tax()
    if g is not None:
        p = p.merge(g, on="number", how="left")
    fam = load_families()
    if fam is not None:
        p = p.merge(fam, on="desig", how="left")
    p.to_parquet(out)
    return p


if __name__ == "__main__":
    p = build()
    print(len(p), "rows;", p["D"].notna().sum(), "with D;",
          p.get("gaia_tax", pd.Series(dtype=float)).notna().sum(), "with Gaia DR4 tax;",
          p.get("fin", pd.Series(dtype=float)).notna().sum(), "in known families")

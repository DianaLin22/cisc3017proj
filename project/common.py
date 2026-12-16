"""Shared data loading and cleaning for the CISC3017 biostatistics project."""
from pathlib import Path
import numpy as np
import pandas as pd

SEED = 42
np.random.seed(SEED)

ROOT = Path(__file__).resolve().parent
DATA = ROOT.parent / "biostatistical pipeline"
OUT_T = ROOT / "outputs" / "tables"
OUT_F = ROOT / "outputs" / "figures"
OUT_T.mkdir(parents=True, exist_ok=True)
OUT_F.mkdir(parents=True, exist_ok=True)

MAJOR_SPECIES = ["CMV", "EBV", "InfluenzaA", "SARS-CoV-2"]

RENAME = {
    "Gene": "gene", "CDR3": "cdr3", "V": "v", "J": "j", "Species": "species",
    "MHC A": "mhc_a", "MHC B": "mhc_b", "MHC class": "mhc_class",
    "Epitope": "epitope", "Epitope gene": "epitope_gene",
    "Epitope species": "epitope_species", "Reference": "reference",
    "Method": "method", "Meta": "meta", "CDR3fix": "cdr3fix", "Score": "score",
}

FILES = {
    "inclass": DATA / "inclass_dataset.xlsx",
    "outclass": DATA / "out-of-class dataset.xlsx",
}


def load_raw(name):
    return pd.read_excel(FILES[name], sheet_name=0).rename(columns=RENAME)


def prepare(df):
    """Clean types, add CDR3 length, flag non-standard CDR3 (kept for audit)."""
    df = df.copy()
    df["cdr3"] = df["cdr3"].astype(str).str.strip().str.upper()
    df["cdr3_len"] = df["cdr3"].str.len()
    df["valid_cdr3"] = df["cdr3"].str.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY]+")
    return df


def load_major(name, dedupe=True):
    """Rows for the four major viral epitope species; dedupe TCR-epitope pairs."""
    df = prepare(load_raw(name))
    df = df[df["epitope_species"].isin(MAJOR_SPECIES)].copy()
    if dedupe:
        df = df.drop_duplicates(subset=["gene", "cdr3", "epitope"]).reset_index(drop=True)
    return df

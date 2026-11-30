import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# From the public files downloaded as they are into dati/trascrittomica/ (TCGA TOIL from UCSC Xena, DepMap 24Q4: see reproduce/data.tsv, group espr)
# makes tcga.parquet and ccle.parquet (samples x genes, log2(TPM+1), common protein-coding genes) and labels.tsv.
# usage: python prepare_tcga_ccle_expression.py [output folder]
import sys
from pathlib import Path

import numpy as np
import pandas as pd

D = Path(DATI) / "trascrittomica"; OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else D

# _primary_disease of TCGA -> short code. COAD and READ joined (indistinguishable
# by expression); GBM and LGG joined into GLIOMA (the "ASTR" lines do not say the grade).
TCGA = {
    "breast invasive carcinoma": "BRCA", "kidney clear cell carcinoma": "KIRC",
    "lung adenocarcinoma": "LUAD", "ovarian serous cystadenocarcinoma": "OV",
    "lung squamous cell carcinoma": "LUSC", "glioblastoma multiforme": "GLIOMA",
    "head & neck squamous cell carcinoma": "HNSC",
    "uterine corpus endometrioid carcinoma": "UCEC", "stomach adenocarcinoma": "STAD",
    "thyroid carcinoma": "THCA", "prostate adenocarcinoma": "PRAD",
    "colon adenocarcinoma": "COADREAD", "brain lower grade glioma": "GLIOMA",
    "skin cutaneous melanoma": "SKCM", "liver hepatocellular carcinoma": "LIHC",
    "bladder urothelial carcinoma": "BLCA", "cervical & endocervical cancer": "CESC",
    "sarcoma": "SARC", "esophageal carcinoma": "ESCA",
    "pancreatic adenocarcinoma": "PAAD", "rectum adenocarcinoma": "COADREAD",
    "testicular germ cell tumor": "TGCT", "mesothelioma": "MESO",
    "uveal melanoma": "UVM", "uterine carcinosarcoma": "UCS",
    "cholangiocarcinoma": "CHOL",
}

# OncotreeCode of the cell lines -> TCGA code. Only one-to-one matches; excluded
# on purpose: RCC (not specified), ASTR->GLIOMA yes but ODG/MBL no, SCLC and
# generic NSCLC, non-serous ovarian, anaplastic thyroid, DCIS, blood.
CCLE = {
    "BLCA": "BLCA", "COAD": "COADREAD", "READ": "COADREAD", "MACR": "COADREAD",
    "IDC": "BRCA", "BRCA": "BRCA", "ILC": "BRCA", "BRCNOS": "BRCA",
    "GB": "GLIOMA", "ASTR": "GLIOMA", "ODG": "GLIOMA",
    "CESC": "CESC", "ECAD": "CESC",
    "ESCC": "ESCA", "ESCA": "ESCA", "STAD": "STAD", "TSTAD": "STAD", "DSTAD": "STAD",
    "UM": "UVM", "OCSC": "HNSC", "HNSC": "HNSC", "LXSC": "HNSC", "HPHSC": "HNSC",
    "CCRCC": "KIRC", "HCC": "LIHC", "LUAD": "LUAD", "LUSC": "LUSC",
    "HGSOC": "OV", "SOC": "OV", "PAAD": "PAAD", "PLEMESO": "MESO", "PLBMESO": "MESO",
    "PRAD": "PRAD", "MEL": "SKCM", "SKCM": "SKCM", "ACRM": "SKCM",
    "LMS": "SARC", "MFH": "SARC", "DDLS": "SARC", "SYNS": "SARC",
    "EMBCA": "TGCT", "THPA": "THCA", "THFO": "THCA",
    "UCEC": "UCEC", "UCS": "UCS", "IHCH": "CHOL", "EHCH": "CHOL",
}


def main():
    # --- cell lines
    ccle = pd.read_csv(D / "CCLE_TPMLogp1.csv", index_col=0)
    ccle.columns = [c.split(" (")[0] for c in ccle.columns]
    ccle = ccle.T.groupby(level=0).mean().T  # duplicated symbols
    model = pd.read_csv(D / "Model.csv").set_index("ModelID")
    lab_c = model.loc[ccle.index, "OncotreeCode"].map(CCLE)
    ccle = ccle[lab_c.notna().values]
    lab_c = lab_c.dropna()

    # --- tumors
    ph = pd.read_csv(D / "TCGA_phenotype.tsv.gz", sep="\t")
    ph["type"] = ph["_primary_disease"].map(TCGA)
    keep = (ph.sample_type_id == 1) | ((ph.sample_type_id == 6) & (ph.type == "SKCM"))
    ph = ph[keep & ph.type.notna()].set_index("sample")

    pm = pd.read_csv(D / "probemap_gencode23.tsv", sep="\t")
    sym = dict(zip(pm["id"], pm["gene"]))
    genes = set(ccle.columns)
    parts = []
    reader = pd.read_csv(D / "tcga_RSEM_gene_tpm.gz", sep="\t", index_col=0, chunksize=5000)
    for chunk in reader:
        chunk.index = chunk.index.map(sym)
        chunk = chunk[chunk.index.isin(genes)]
        cols = [c for c in chunk.columns if c in ph.index]
        parts.append(chunk[cols])
    tcga = pd.concat(parts)
    tcga = np.log2(np.clip(2.0 ** tcga - 0.001, 0, None) + 1)  # -> log2(TPM+1)
    tcga = tcga.groupby(level=0).mean().T

    common = sorted(set(tcga.columns) & set(ccle.columns))
    tcga, ccle = tcga[common].astype("float32"), ccle[common].astype("float32")
    labels = pd.concat([
        pd.DataFrame({"sample": tcga.index, "dataset": "tcga", "type": ph.loc[tcga.index, "type"].values}),
        pd.DataFrame({"sample": ccle.index, "dataset": "ccle", "type": lab_c.loc[ccle.index].values}),
    ])
    tcga.to_parquet(OUT / "tcga.parquet")
    ccle.to_parquet(OUT / "ccle.parquet")
    labels.to_csv(OUT / "labels.tsv", sep="\t", index=False)
    print("geni comuni:", len(common))
    print(labels.groupby(["type", "dataset"]).size().unstack(fill_value=0).to_string())


if __name__ == "__main__":
    main()

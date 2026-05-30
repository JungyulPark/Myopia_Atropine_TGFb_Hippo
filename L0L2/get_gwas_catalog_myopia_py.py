import pandas as pd
import urllib.request
import os
import re
import sys
import zipfile

URL_FULL = "ftp://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/gwas-catalog-associations_ontology-annotated-full.zip"
DIR_RAW = r"C:\Projectbulid\Myopia\raw_data\GWAS_Catalog"
LOCAL_ZIP = os.path.join(DIR_RAW, "gwas_catalog_full.zip")
LOCAL_FULL = os.path.join(DIR_RAW, "gwas_catalog_full.tsv")
OUT_FILTERED = os.path.join(DIR_RAW, "gwas_catalog_myopia.tsv")

os.makedirs(DIR_RAW, exist_ok=True)

if not os.path.exists(LOCAL_FULL):
    if not os.path.exists(LOCAL_ZIP):
        print(f"Downloading GWAS Catalog ZIP (~60 MB)\n  URL : {URL_FULL}")
        urllib.request.urlretrieve(URL_FULL, LOCAL_ZIP)
    print("Unzipping...")
    with zipfile.ZipFile(LOCAL_ZIP, 'r') as zip_ref:
        extracted = zip_ref.namelist()[0]
        zip_ref.extract(extracted, DIR_RAW)
        os.rename(os.path.join(DIR_RAW, extracted), LOCAL_FULL)
else:
    print(f"Cached full catalog found: {LOCAL_FULL}")

print("Reading full catalog...")
gwas = pd.read_csv(LOCAL_FULL, sep="\t", quotechar='"', low_memory=False, encoding="utf-8")
print(f"Total associations: {len(gwas)}")

cols = gwas.columns
disease_col = next((c for c in cols if re.match(r"^DISEASE.?TRAIT$", c, flags=re.IGNORECASE)), None)
mapped_col = next((c for c in cols if re.match(r"^MAPPED.?TRAIT$", c, flags=re.IGNORECASE)), None)

if disease_col is None:
    print("DISEASE/TRAIT column not found")
    sys.exit(1)

print(f"Trait columns: {disease_col}, {mapped_col if mapped_col else '(no MAPPED_TRAIT)'}")

keywords = r"(myopia|myopic|refractive\s*error|spherical\s*equivalent|axial\s*length|hyperopia)"
mask = gwas[disease_col].str.contains(keywords, case=False, na=False)
if mapped_col:
    mask = mask | gwas[mapped_col].str.contains(keywords, case=False, na=False)

filt = gwas[mask].copy()
print(f"Filtered (myopia-related): {len(filt)}")

if len(filt) > 0:
    print("\nTop 10 traits in filtered set:")
    trait_counts = filt[disease_col].value_counts()
    for trait, count in list(trait_counts.items())[:10]:
        print(f"  {count:4d}  {trait}")

filt.to_csv(OUT_FILTERED, sep="\t", index=False)
print(f"\nWritten: {OUT_FILTERED}")

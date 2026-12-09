import hashlib,io,json,pathlib,zipfile,openpyxl
p=pathlib.Path("intake/m2.zip")
assert hashlib.sha256(p.read_bytes()).hexdigest()=="9411bae036b51a10e7d587265c7c60fb4f6fe679edbf8ef2c8f446863c378c86"
with zipfile.ZipFile(p) as z: raw=z.read("S0007485324000816sup002.xlsx")
assert hashlib.sha256(raw).hexdigest()=="edfc7f1642bd51f59d2e276185b2dd1d07c4904c9adc0c965430b2e8869eb8e5"
w=openpyxl.load_workbook(io.BytesIO(raw),read_only=True,data_only=True)
rows=list(w["SpeciesPerSite"].values)
assert len(rows)==168 and rows[2][:4]==("Family","Species","Steiner Nr","mean fore wing length [mm]")
v={r[1]:r[3] for r in rows[3:]}
j=json.loads(pathlib.Path("prospective/taxonomic_rank/G3_TRAIT_INPUT.json").read_text())
assert len(v)==165 and len(j["moth"])==12
assert all(v[s]==x for s,x in j["moth"].items())
print("G3_TRAIT_MOTH_READBACK 12 exact labels and values")

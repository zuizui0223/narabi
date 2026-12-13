"""Coordinate support, no height outcomes scored or exact coordinates exported."""
import argparse,collections as C,itertools as I,json,pathlib as P,sys
ROOT=P.Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/"prospective/avian_external_transfer"))
from g9 import source,HASH
OUT=ROOT/"results/pointcloud_coordinate";OUT.mkdir(parents=True,exist_ok=True)
def census(d,cut):
    cells=d.groupby(["Location","Species"]).size()
    sets={s:set(z.index.get_level_values("Species")) for s,z in cells[cells>=cut].groupby(level="Location")}
    distinct=set();contrasts=0;repeated=0
    for a,b in I.combinations(sets,2):
        q=list(I.combinations(sorted(sets[a]&sets[b]),2))
        if q:contrasts+=1;repeated+=len(q);distinct.update(q)
    led=[]
    for site,te in d.groupby("Location"):
        tr=d[d.Location!=site].groupby("Species").agg(n=("Species","size"),sites=("Location","nunique"))
        ok=set(tr[(tr.n>=5)&(tr.sites>=2)].index)
        for s,n in te.groupby("Species").size().items():
            if n>=cut and s in ok:led.append((site,s,int(n)))
    support=dict(events=sum(x[2] for x in led),sites=len({x[0] for x in led}),species=len({x[1] for x in led}),cells=len(led))
    return dict(cut=cut,source_events=len(d),source_sites=d.Location.nunique(),source_species=d.Species.nunique(),cells_ge_cut=int((cells>=cut).sum()),held=support,gate=bool(support["events"]>=100 and support["sites"]>=5 and support["species"]>=10 and support["cells"]>=20),direct_pair_support=dict(site_contrasts=contrasts,repeated_comparisons=repeated,distinct_pairs=len(distinct),species=len({s for p in distinct for s in p})))
def main():
    ap=argparse.ArgumentParser();ap.add_argument("archive",type=P.Path);args=ap.parse_args()
    d,audit=source(args.archive);usa=d["USA"]
    g=usa[usa.Latitude.between(24,50)&usa.Longitude.between(-125,-66)]
    coords=g.groupby(["Latitude","Longitude"]).agg(n=("Species","size"),localities=("Location","nunique"),years=("year","nunique"))
    result=dict(source_sha256=HASH,usa_events=len(usa),geo_events=len(g),unique_coordinates=len(coords),coordinate_reused=int((coords.n>1).sum()),coordinate_multiple_localities=int((coords.localities>1).sum()),coordinate_multiple_years=int((coords.years>1).sum()),year_counts={str(int(y)):int(n) for y,n in g.year.value_counts().sort_index().items()},precision_verified=False,independent_availability=False,all=[census(usa,c) for c in [3,5]],geo=[census(g,c) for c in [3,5]])
    print("V1C_COORD "+json.dumps(result,default=int,allow_nan=False),flush=True)
    (OUT/"COORD_RESULT.json").write_text(json.dumps(result,default=int,indent=2,allow_nan=False)+"\n")
if __name__=="__main__":main()

"""Secondary check of the paired change from full-resolution to pyramid DAPI."""
from phase2.s08.compare import HERE,ROOT,run,np,json
from phase2.s07.dapi_check import Image, CACHE, pool, peak, read_he, stats, core


def main():
    old=json.loads((HERE.parent/"s07/dapi_check.json").read_text())
    row,=[r for r in run.inventory() if r["code"]=="B08"]
    assert run.sha256(CACHE)==old["dapi_sha256"]
    assert run.sha256(row["he"]["path"])==old["he_sha256"]
    he,size=read_he(row["he"]["path"])
    Image.MAX_IMAGE_PIXELS=180000000
    with Image.open(CACHE) as im:
        assert im.size==size
        full=core.dog(np.concatenate([pool(np.asarray(im.crop((0,y,size[0],min(y+128,size[1])))))
                                      for y in range(0,size[1],128)]))
    src=run.OUT/"samples/B08.tiles.npz"
    assert run.sha256(src)==old["field_sha256"]
    with np.load(src) as z:
        vf={k[5:]:z[k] for k in z.files if k.startswith("vote_")}
    keep=core.confident(vf)
    c=np.rint((np.stack([vf["tx"],vf["ty"]],1)[keep]+.5)*100/.85).astype(int)
    assert len(c)==old["all"]["n"]==221
    a=np.array([peak(he[y-70:y+70,x-70:x+70],full[y-50:y+50,x-50:x+50]) for x,y in c])
    with np.load(ROOT/"B08.npz") as z:
        b=z["a"]
        high=np.linalg.norm(z["ref"],axis=1)>5
    norm=lambda u:np.linalg.norm(u[:,:2],axis=1)
    orig,level=norm(a)>5,norm(b)>5
    assert sum(orig & high)==old["high"]["above5"] and sum(orig & ~high)==old["low"]["above5"]
    assert abs(np.median(norm(a))-old["all"]["displacement_um"]["median"])<1e-6
    out=dict(n=len(a),vector_change_um=stats(norm(a-b)),original_only=int(sum(orig&~level)),
             median_pyramid_minus_original_xy_um=np.median(b[:,:2]-a[:,:2],axis=0).tolist(),
             pyramid_only=int(sum(level&~orig)),unchanged=int(sum(orig==level)))
    (HERE/"pilot.json").write_text(json.dumps(out,indent=2)+"\n")
    print(out)


if __name__=="__main__":
    main()

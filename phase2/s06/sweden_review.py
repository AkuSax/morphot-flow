"""Optional Swedish review. Store human decisions separately from generated queues."""
import csv
import hashlib
import json
import os
import random
from zipfile import ZipFile
from PIL import Image, ImageDraw
from .visium.run_checks import ALIGN_ZIP, HE_DIR, ORD_KEY, OV_DIR, OUT_LOCAL, load_alignment

ROOT = OUT_LOCAL/"human"
LOG = ROOT/"events.jsonl"


def queue():
    with (OUT_LOCAL/"private/review_subset.csv").open() as f:
        crops = [r["code"] for r in csv.DictReader(f)]
    keys = json.loads((OV_DIR/"overlay_key.json").read_text())["entries"]
    if len(set(crops)) != len(crops) or not set(crops)<=set(keys):
        raise ValueError("Invalid crop queue")
    items = list(range(25))
    random.Random(20261220).shuffle(items)
    return items+crops


def render(item):
    if isinstance(item,str):
        with Image.open(OV_DIR/"overlays"/(item+".png")) as im:
            return im.convert("RGB"),None
    key = json.loads(ORD_KEY.read_text())[f"{item:02}"]
    with ZipFile(ALIGN_ZIP) as z:
        a = load_alignment(z,key)
    limit = Image.MAX_IMAGE_PIXELS
    try:
        Image.MAX_IMAGE_PIXELS = 155000000
        with Image.open(HE_DIR/f"{item:02}.jpg") as source:
            w,h = source.size
            source.draft("RGB",(1100,1100))
            base = source.convert("RGB")
            base.thumbnail((1400,1400))
    finally:
        Image.MAX_IMAGE_PIXELS = limit
    im = base.copy()
    draw = ImageDraw.Draw(im)
    for pts,dia,color in [(a["xy"][a["tissue"]],a["dia"],"#00ee44"),
                          (a["fid_xy"],a["fid_dia"],"#00bbff")]:
        r = dia*im.width/w/2
        for x,y in pts:
            x,y = x*im.width/w,y*im.height/h
            draw.ellipse((x-r,y-r,x+r,y+r),outline=color)
    return im,base


def replay(lines, digest):
    state = []
    for line in lines:
        event = json.loads(line)
        if event["queue"] != digest:
            raise ValueError("Review queue changed")
        if event["decision"]=="undo":
            state.pop()
        else:
            state.append(event["decision"])
    return state


def followup(items, state, entries):
    if len(items)!=len(state):
        raise ValueError("Finish the first Swedish review")
    flagged = {i if isinstance(i,int) else entries[i]["ordinal"]
               for i,v in zip(items,state) if v!="consistent"}
    extra = sorted(k for k,v in entries.items() if k not in items and v["ordinal"] in flagged)
    random.Random(6).shuffle(extra)
    return extra


def main():
    import sys
    import tkinter as tk
    from PIL import ImageTk
    items = queue()
    digest = hashlib.sha256(json.dumps(items).encode()).hexdigest()
    log = LOG
    if sys.argv[1:]==["--followup"]:
        entries = json.loads((OV_DIR/"overlay_key.json").read_text())["entries"]
        items = followup(items,replay(LOG.read_text().splitlines(),digest),entries)
        digest = hashlib.sha256(json.dumps(items).encode()).hexdigest()
        log = ROOT/"followup.jsonl"
    ROOT.mkdir(parents=True,exist_ok=True)
    root = tk.Tk()
    root.title("Visium review")
    info = tk.Label(root)
    info.pack()
    bar = tk.Frame(root)
    bar.pack()
    pic = tk.Label(root)
    pic.pack()
    def show(action=None):
        state = replay(log.read_text().splitlines() if log.exists() else [],digest)
        if action and ((action=="undo" and state) or (action!="undo" and len(state)<len(items))):
            with log.open("a") as f:
                f.write(json.dumps(dict(queue=digest,index=len(state),decision=action))+"\n")
                f.flush()
                os.fsync(f.fileno())
            return show()
        if len(state)==len(items):
            info.config(text="Review complete. Close this window.")
            pic.config(image="")
            return
        marked,clean = render(items[len(state)])
        info.config(text=f"{len(state)+1} / {len(items)}   Green circles show tissue spots. Check boundaries. "
                    + ("Blue circles show fiducials. Hold Space to hide marks." if clean else "Use Uncertain if the crop lacks context."))
        def display(img):
            img.thumbnail((root.winfo_screenwidth()-120,root.winfo_screenheight()-220))
            pic.photo = ImageTk.PhotoImage(img)
            pic.config(image=pic.photo)
        display(marked)
        root.bind("<KeyPress-space>",lambda e:display(clean or marked))
        root.bind("<KeyRelease-space>",lambda e:display(marked))
    for title in ("Consistent","Displaced","Uncertain","Undo"):
        tk.Button(bar,text=title,takefocus=False,command=lambda t=title:show(t.lower())).pack(side="left")
    show()
    root.mainloop()


if __name__=="__main__":
    main()


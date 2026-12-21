"""Self-contained interactive donor summary with an accessible data table."""
from pathlib import Path
import csv,json
P=Path(__file__).resolve().parent
rows=list(csv.DictReader((P/"point_donors.csv").open()))
series=[]
for group,points,family,label in [
    ("primary","pool","axis","Original · axis"),("primary","pool","diagonal","Original · diagonal"),
    ("TMA5","nuclear","axis","TMA5 · axis"),("TMA5","nuclear","diagonal","TMA5 · diagonal")]:
    r=[x for x in rows if (x["cohort"],x["points"],x["family"])==(group,points,family)]
    series.append([label,[[int(x["m"]),*[round(float(x[k])*100,3) for k in ("mean","lower","upper")]] for x in r]])
html="""<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<style>body{margin:0;color:var(--foreground,#24343a);font:14px var(--font-sans,Arial)}p{line-height:1.4}svg{width:100%;height:220px}text{fill:currentColor;font-size:13px}table{border-collapse:collapse;width:100%;font-variant-numeric:tabular-nums}td,th{padding:5px;text-align:right;border-bottom:1px solid var(--border,#ccc)}td:first-child,th:first-child{text-align:left}input{width:60%;vertical-align:middle}</style>
<body><strong>Points that stay in the same prediction tile</strong>
<p>Each donor has equal weight. The original cohort uses pooled points. TMA5 uses nuclear points only.</p>
<svg viewBox="0 0 540 220" role="img" aria-label="Retention decreases as translation grows. Diagonal shifts reduce retention more at 5 micrometres."></svg>
<label>Shift <input type="range" min="0" max="13" value="5" id="pick"> <b id="value"></b></label>
<table><thead><tr><th>Translation</th><th>Retained</th><th>95% interval</th></tr></thead><tbody></tbody></table>
<p>Intervals use donor resampling. Geometric retention cannot establish expression accuracy.</p>
<script>
const data=DATA, svg=document.querySelector('svg'), pick=document.querySelector('input');
const colors=['var(--chart-1,#176d88)','var(--chart-2,#be632d)'];
function render(){
let i=+pick.value,m=data[0][1][i][0],x=t=>48+t*9.4,y=v=>186-v*1.68;
document.querySelector('#value').textContent=m+' µm';
let s='';
for(let v=0;v<=100;v+=25)s+='<text x="40" text-anchor="end" y="'+(y(v)+4)+'">'+v+'%</text><path stroke="currentColor" opacity=".16" d="M48 '+y(v)+'h470"/>';
for(let v=0;v<=50;v+=10)s+='<text text-anchor="middle" x="'+x(v)+'" y="207">'+v+'</text>';
s+='<path stroke="currentColor" opacity=".45" d="M'+x(m)+' 18V186"/>';
document.querySelector('tbody').innerHTML=data.map(([name,pts],j)=>{
let [t,v,l,h]=pts[i],c=colors[j%2];
s+='<polyline fill="none" stroke="'+c+'" stroke-width="'+(j<2?3:1.8)+'" stroke-dasharray="'+(j<2?'none':'4 4')+'" points="'+pts.map(p=>x(p[0])+','+y(p[1])).join(' ')+'"/><circle cx="'+x(t)+'" cy="'+y(v)+'" r="4" fill="'+c+'"/>';
return '<tr><td style="color:'+c+'">'+name+'</td><td>'+v.toFixed(1)+'%</td><td>'+l.toFixed(1)+'–'+h.toFixed(1)+'%</td></tr>'}).join('');
svg.innerHTML=s}
pick.oninput=render;render()</script></body></html>"""
(P/"sensitivity.html").write_text(html.replace("DATA",json.dumps(series)),encoding="utf-8")

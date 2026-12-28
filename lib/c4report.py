#!/usr/bin/env python3
"""c4report.py — per-run summary table and self-contained HTML dashboard.

Reads only files that `c4walker run` wrote under OUTDIR and writes:

  summary/summary.tsv        one row per sample
  summary/summary_long.tsv   sample, metric, value, source file
  summary/dashboard.html     no external resources; every value is in the tables

A metric whose source file is absent is left empty, never estimated.
Tab-separated files placed in OUTDIR/summary/tables/*.tsv are shown as extra
tables; leading "# title: ..." and "# note: ..." lines set the heading and text.
Standard library only.
"""
import argparse
import datetime
import glob
import html
import json
import os
import re
import statistics

METRICS = [  # key, column heading, definition, kind
    ("reads_total", "Reads sequenced", "Primary records in the unfiltered BAM (both mates counted for paired-end data).", "int"),
    ("mapped_pct", "Mapped %", "Primary mapped records / reads sequenced.", "pct"),
    ("mito_pct", "Mitochondrial %", "Alignments on the mitochondrial contig / all alignments in the unfiltered BAM.", "pct"),
    ("reads_filtered", "Reads passing filters", "Records left after contig, flag, MAPQ and blacklist filtering, before duplicate removal.", "int"),
    ("dup_pct", "Duplicate %", "Records marked duplicate by samtools markdup / records examined, after filtering.", "pct"),
    ("reads_final", "Reads in final BAM", "Records in the BAM used for peaks, tracks and FRiP.", "int"),
    ("final_pct", "Final %", "Reads in final BAM / reads sequenced.", "pct"),
    ("nrf", "NRF", "Distinct fragment locations / fragments, before duplicate removal.", "f3"),
    ("pbc1", "PBC1", "Locations seen once / distinct locations.", "f3"),
    ("pbc2", "PBC2", "Locations seen once / locations seen twice.", "f2"),
    ("median_fragment", "Median fragment (bp)", "Median insert size of properly paired fragments in the final BAM (paired-end only).", "int"),
    ("peak_type", "Peak type", "MACS output type: narrowPeak or broadPeak.", "str"),
    ("peaks", "Peaks", "Lines in the MACS peak file.", "int"),
    ("median_peak_width", "Median peak width (bp)", "Median of end - start over the peak file.", "int"),
    ("frip", "FRiP", "Final reads overlapping a peak by at least 1 bp / reads in final BAM.", "f3"),
    ("tss_enrichment", "TSS enrichment", "Highest 10-bp bin of the 5'-end profile within 2 kb of TSSs / mean of the outer 100 bp on each side.", "f2"),
    ("nsc", "NSC", "Normalised strand cross-correlation coefficient (phantompeakqualtools; ChIP-seq only).", "f3"),
    ("rsc", "RSC", "Relative strand cross-correlation coefficient (phantompeakqualtools; ChIP-seq only).", "f3"),
]


def read_samples(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\r\n").split("\t")
            if not f[0] or f[0] == "SAMPLE_ID" or f[0].startswith("#"):
                continue
            f += [""] * (7 - len(f))
            rows.append({"id": f[0], "assay": f[3].upper(), "mark": f[4] or "NA",
                         "control": f[5] or "None", "lib": f[6].upper()})
    used = {r["control"] for r in rows}
    for r in rows:
        r["is_control"] = r["id"] in used
    return rows


def lines(path):
    with open(path) as fh:
        return fh.read().splitlines()


def flagstat(path):
    out = {}
    for ln in lines(path):
        m = re.match(r"(\d+) \+ \d+ (.+?)(?: \(.*)?$", ln)
        if m:
            out[m.group(2)] = int(m.group(1))
    return out


def collect(outdir, sample, mito):
    """-> metrics {key: (value, source)}, fragment histogram, TSS profile"""
    sid = sample["id"]
    q = os.path.join(outdir, "qc", sid)
    m, frag, tss = {}, [], []

    def src(name):
        p = os.path.join(q, name)
        return p if os.path.exists(p) else None

    def put(key, value, *paths):
        m[key] = (value, ";".join(os.path.relpath(p, outdir) for p in paths))

    raw = src(sid + ".raw.flagstat.txt")
    total = None
    if raw:
        fs = flagstat(raw)
        total = fs.get("primary")
        put("reads_total", total, raw)
        if total:
            put("mapped_pct", 100 * fs["primary mapped"] / total, raw)
            put("_mapped", fs["primary mapped"], raw)
    idx = src(sid + ".raw.idxstats.txt")
    if idx and mito:
        n = {f[0]: int(f[2]) for f in (ln.split("\t") for ln in lines(idx)) if len(f) > 2}
        if mito in n and sum(n.values()):
            put("mito_pct", 100 * n[mito] / sum(n.values()), idx)
    pre = src(sid + ".predup.flagstat.txt")
    if pre:
        put("reads_filtered", flagstat(pre)["in total"], pre)
    dup = src(sid + ".markdup.txt")
    if dup:
        d = dict(ln.split(": ", 1) for ln in lines(dup) if ": " in ln)
        if int(d.get("EXAMINED", 0)):
            put("dup_pct", 100 * int(d["DUPLICATE TOTAL"]) / int(d["EXAMINED"]), dup)
    fin = src(sid + ".flagstat.txt")
    if fin:
        n = flagstat(fin)["in total"]
        put("reads_final", n, fin)
        if total:
            put("final_pct", 100 * n / total, fin, raw)
    cx = src(sid + ".complexity.tsv")
    if cx:
        h, v = (ln.split("\t") for ln in lines(cx)[:2])
        row = dict(zip(h, v))
        for key, col in (("nrf", "NRF"), ("pbc1", "PBC1"), ("pbc2", "PBC2")):
            if row[col] != "NA":
                put(key, float(row[col]), cx)
    st = src(sid + ".stats.txt")
    if st and sample["lib"] == "PE":
        hist = [(int(f[1]), int(f[2])) for f in (ln.split("\t") for ln in lines(st)) if f[0] == "IS"]
        n = sum(c for _, c in hist)
        if n:
            acc = 0
            for size, c in hist:
                acc += c
                if acc >= n / 2:
                    put("median_fragment", size, st)
                    break
            bins = [0] * 200                          # 5-bp bins, 0-1000 bp
            for size, c in hist:
                if size < 1000:
                    bins[size // 5] += c
            frag = [[i * 5 + 2.5, 100 * c / n] for i, c in enumerate(bins)]
    for kind in ("narrowPeak", "broadPeak"):
        p = os.path.join(outdir, "peaks", sid, "%s_peaks.%s" % (sid, kind))
        if os.path.exists(p):
            w = [int(f[2]) - int(f[1]) for f in (ln.split("\t") for ln in lines(p)) if len(f) > 2]
            put("peak_type", kind, p)
            put("peaks", len(w), p)
            if w:
                put("median_peak_width", int(statistics.median(w)), p)
            break
    fr = src(sid + ".frip.txt")
    if fr:
        put("frip", float(lines(fr)[1].split("\t")[3]), fr)
    tp = src(sid + ".tss_profile.tsv")
    if tp:
        rows = [ln.split("\t") for ln in lines(tp)[1:]]
        if rows and rows[0][2] != "NA":
            tss = [[int(r[0]), float(r[2])] for r in rows]
            put("tss_enrichment", max(v for _, v in tss), tp)
    spp = src(sid + ".spp.txt")
    if spp and lines(spp):
        f = lines(spp)[-1].split("\t")
        if len(f) >= 10:
            put("nsc", float(f[8]), spp)
            put("rsc", float(f[9]), spp)
    return m, frag, tss


def extra_tables(outdir):
    out = []
    for p in sorted(glob.glob(os.path.join(outdir, "summary", "tables", "*.tsv"))):
        title, note, rows = os.path.basename(p), "", []
        for ln in lines(p):
            if ln.startswith("# title:"):
                title = ln[8:].strip()
            elif ln.startswith("# note:"):
                note = (note + " " + ln[7:].strip()).strip()
            elif ln:
                rows.append(ln.split("\t"))
        out.append({"title": title, "note": note, "rows": rows, "source": os.path.relpath(p, outdir)})
    return out


def fmt(value, kind):
    if value is None:
        return ""
    if kind == "int":
        return "{:,}".format(int(value))
    if kind == "pct":
        return "%.1f" % value
    if kind in ("f2", "f3"):
        return "%.*f" % (int(kind[1]), value)
    return str(value)


def table_html(head, rows):
    """Columns that hold only numbers (or empty/NA cells) are right-aligned."""
    e = html.escape
    num = [i > 0 and all(re.match(r"(-?[\d,]*\.?\d+|NA|)$", r[i]) for r in rows if i < len(r))
           and any(i < len(r) and r[i] not in ("", "NA") for r in rows) for i in range(max(map(len, [head] + rows)))]
    h = "".join('<th scope="col"%s>%s</th>' % (' class="n"' if num[i] else "", e(c)) for i, c in enumerate(head))
    b = "".join("<tr>" + "".join(
        ('<th scope="row">%s</th>' if i == 0 else '<td class="n">%s</td>' if num[i] else "<td>%s</td>") % e(c)
        for i, c in enumerate(r)) + "</tr>" for r in rows)
    return '<div class="scroll"><table><thead><tr>%s</tr></thead><tbody>%s</tbody></table></div>' % (h, b)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--samples", required=True)
    ap.add_argument("--mito", default="chrM")
    ap.add_argument("--title", default="c4walker")
    ap.add_argument("--version", default="")
    a = ap.parse_args()

    out = os.path.join(a.outdir, "summary")
    os.makedirs(out, exist_ok=True)
    samples = read_samples(a.samples)
    data = []
    for s in samples:
        m, frag, tss = collect(a.outdir, s, a.mito)
        data.append((s, m, frag, tss))

    keys = [k for k, _, _, _ in METRICS]
    with open(os.path.join(out, "summary.tsv"), "w") as fh:
        fh.write("\t".join(["sample", "assay", "mark", "control", "libtype"] + keys) + "\n")
        for s, m, _, _ in data:
            vals = [("%.6g" % m[k][0] if isinstance(m[k][0], float) else str(m[k][0])) if k in m else "" for k in keys]
            fh.write("\t".join([s["id"], s["assay"], s["mark"], s["control"], s["lib"]] + vals) + "\n")
    with open(os.path.join(out, "summary_long.tsv"), "w") as fh:
        fh.write("sample\tmetric\tvalue\tsource\n")
        for s, m, _, _ in data:
            for k in keys:
                if k in m:
                    v = m[k][0]
                    fh.write("%s\t%s\t%s\t%s\n" % (s["id"], k, "%.6g" % v if isinstance(v, float) else v, m[k][1]))

    js = []
    for s, m, frag, tss in data:
        get = lambda k: m[k][0] if k in m else None
        js.append({"id": s["id"], "assay": s["assay"], "control": s["is_control"], "frag": frag, "tss": tss,
                   "total": get("reads_total"), "mapped": get("_mapped"), "filtered": get("reads_filtered"),
                   "final": get("reads_final"), "frip": get("frip"), "peaks": get("peaks")})
    head = ["Sample", "Assay", "Mark", "Control"] + [h for _, h, _, _ in METRICS]
    rows = [[s["id"], s["assay"], s["mark"], s["control"]] +
            [fmt(m[k][0], kind) if k in m else "" for k, _, _, kind in METRICS] for s, m, _, _ in data]
    extras = "".join("<section><h2>%s</h2><p>%s</p>%s<p class=\"src\">Source: %s</p></section>" % (
        html.escape(t["title"]), html.escape(t["note"]),
        table_html(t["rows"][0], t["rows"][1:]) if t["rows"] else "", html.escape(t["source"])) for t in extra_tables(a.outdir))
    page = TEMPLATE
    for tag, value in {
        "@TITLE@": html.escape(a.title),
        "@META@": html.escape("%d samples. c4walker %s. Report written %s." % (
            len(samples), a.version, datetime.datetime.now().strftime("%Y-%m-%d %H:%M"))),
        "@TABLE@": table_html(head, rows),
        "@DEFS@": "".join("<dt>%s</dt><dd>%s</dd>" % (html.escape(h), html.escape(d)) for _, h, d, _ in METRICS),
        "@EXTRA@": extras,
        "@DATA@": json.dumps(js).replace("</", "<\\/"),
    }.items():
        page = page.replace(tag, value)
    with open(os.path.join(out, "dashboard.html"), "w") as fh:
        fh.write(page)
    print("wrote %s" % os.path.join(out, "dashboard.html"))


TEMPLATE = r"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>@TITLE@ — run summary</title>
<style>
:root{color-scheme:light;--page:#f7f7f6;--surface:#fff;--ink:#191919;--ink2:#666;--grid:#e6e6e4;
--s1:#257de0;--s2:#f47230;--s3:#00b894;--s4:#f2a600;--s5:#ee7fac;--s6:#008a17;--s7:#6a4ce2;--s8:#ec4647;--rest:#c9c9c6}
@media (prefers-color-scheme:dark){:root{color-scheme:dark;--page:#111;--surface:#191919;--ink:#efefef;--ink2:#9c9c9c;--grid:#303030;
--s1:#338ced;--s2:#e76624;--s3:#00a888;--s4:#d28e05;--s5:#e24d8b;--s6:#0aac23;--s7:#9887ef;--s8:#eb6263;--rest:#4a4a4a}}
*{box-sizing:border-box}
body{margin:0;background:var(--page);color:var(--ink);font:15px/1.5 system-ui,-apple-system,"Segoe UI",sans-serif}
main{max-width:1180px;margin:0 auto;padding:32px 20px 64px}
h1{font-size:26px;line-height:1.2;margin:0 0 4px;overflow-wrap:anywhere}
h2{font-size:18px;margin:0 0 4px}h3{font-size:14px;margin:0 0 4px}
p{margin:0 0 12px;max-width:75ch}.meta,section p{color:var(--ink2)}.src{font-size:12px;margin:8px 0 0}
section{background:var(--surface);border-radius:8px;padding:20px;margin-top:20px}
.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,440px),1fr));gap:24px}
.scroll{overflow-x:auto}table{border-collapse:collapse;font-size:13px}
th,td{padding:6px 10px;border-bottom:1px solid var(--grid);text-align:left;white-space:nowrap;vertical-align:bottom}
thead th{color:var(--ink2);font-weight:600;white-space:normal;min-width:76px}
.n{text-align:right;font-variant-numeric:tabular-nums}
tbody th{position:sticky;left:0;background:var(--surface);font-weight:600}
dl{display:grid;grid-template-columns:minmax(130px,max-content) 1fr;gap:4px 16px;margin:0;font-size:13px}
dt{font-weight:600}dd{margin:0;color:var(--ink2)}
.legend{display:flex;flex-wrap:wrap;gap:4px 16px;font-size:12px;color:var(--ink2);margin:0 0 8px}
.key{display:inline-block;width:12px;height:12px;border-radius:3px;margin-right:6px;vertical-align:-1px}
.key.l{height:3px;width:16px;vertical-align:4px;border-radius:2px}
svg{display:block;width:100%;height:auto;overflow:visible}svg text{fill:var(--ink2);font-size:12px}svg .v{fill:var(--ink)}
.hit{fill:transparent;outline:none}.hit:focus-visible{stroke:var(--ink);stroke-width:1.5}
#tip{position:fixed;pointer-events:none;background:var(--ink);color:var(--surface);border-radius:6px;padding:8px 10px;font-size:12px;display:none;z-index:9;max-width:320px}
#tip b{font-variant-numeric:tabular-nums}
</style></head><body><main>
<h1>@TITLE@</h1><p class="meta">@META@</p>
<section><h2>Values per sample</h2><p>Empty cells: the value is undefined for that sample, or its source file was not produced. The file behind each value is listed in summary_long.tsv.</p>@TABLE@</section>
<section><h2>Reads by processing outcome</h2><p>Percentage of sequenced reads. The four parts add up to 100%.</p><div id="reads"></div></section>
<section><div class="grid"><div><h2>Fraction of reads in peaks</h2><p>Each sample against its own peak set.</p><div id="frip"></div></div>
<div><h2>Number of peaks</h2><p>Peaks are also called on control samples.</p><div id="peaks"></div></div></div></section>
<section><h2>Fragment sizes</h2><p>Percentage of fragments per 5-bp bin, final BAM, 0–1000 bp. Paired-end samples only.</p><div class="grid" id="frag"></div></section>
<section><h2>Read 5′ ends around transcription start sites</h2><p>10-bp bins, both strands, relative to the mean of the outer 100 bp on each side. Vertical scales differ between assays.</p><div class="grid" id="tss"></div></section>
@EXTRA@
<section><h2>Definitions</h2><dl>@DEFS@</dl></section>
</main><div id="tip" role="status"></div>
<script id="d" type="application/json">@DATA@</script>
<script>
const D=JSON.parse(document.getElementById('d').textContent),NS='http://www.w3.org/2000/svg',tip=document.getElementById('tip');
const el=(p,t,a,x)=>{const e=document.createElementNS(NS,t);for(const k in a)e.setAttribute(k,a[k]);if(x!=null)e.textContent=x;p.appendChild(e);return e};
const div=(p,c)=>{const e=document.createElement('div');if(c)e.className=c;p.appendChild(e);return e};
const N=v=>v>=100?Math.round(v).toLocaleString('en-US'):String(+v.toFixed(3));
function show(e,title,rows){tip.textContent='';const h=div(tip);h.textContent=title;for(const [k,v] of rows){const r=div(tip),b=document.createElement('b');b.textContent=v;r.append(b,' '+k)}
 tip.style.display='block';const q=e.target.getBoundingClientRect(),x=e.clientX||q.left+20,y=e.clientY||q.top;
 tip.style.left=Math.max(4,Math.min(x+14,innerWidth-tip.offsetWidth-8))+'px';tip.style.top=Math.max(4,Math.min(y+14,innerHeight-tip.offsetHeight-8))+'px'}
const hide=()=>{tip.style.display='none'};
function hit(s,a,title,rows){const h=el(s,'rect',{...a,class:'hit',tabindex:0,role:'img','aria-label':title+': '+rows.map(r=>r[1]+' '+r[0]).join(', ')});
 for(const v of ['pointermove','focus'])h.addEventListener(v,e=>show(e,title,rows));for(const v of ['pointerleave','blur'])h.addEventListener(v,hide)}
function legend(p,items,line){const l=div(p,'legend');for(const [n,c] of items){const s=document.createElement('span'),k=document.createElement('span');k.className='key'+(line?' l':'');k.style.background=c;s.append(k,n);l.appendChild(s)}}
const name=d=>d.id+(d.control?' (control)':'');
const lab=Math.max(...D.map(d=>name(d).length))*7+14;
function empty(p){const e=document.createElement('p');e.textContent='No data.';p.appendChild(e)}
function reads(){const p=document.getElementById('reads'),R=D.filter(d=>d.total&&d.mapped!=null&&d.filtered!=null&&d.final!=null);if(!R.length)return empty(p);
 const P=[['Final BAM','var(--s1)'],['Duplicates removed','var(--s2)'],['Mapped, removed by filters','var(--s3)'],['Not mapped','var(--rest)']];legend(p,P);
 const W=1100,H=28,s=el(p,'svg',{viewBox:`0 0 ${W} ${R.length*H+22}`}),w=W-lab-20;
 for(const t of [0,25,50,75,100]){const x=lab+w*t/100;el(s,'line',{x1:x,x2:x,y1:0,y2:R.length*H,stroke:'var(--grid)'});el(s,'text',{x,y:R.length*H+16,'text-anchor':'middle'},t+'%')}
 R.forEach((d,i)=>{const v=[d.final,d.filtered-d.final,d.mapped-d.filtered,d.total-d.mapped];let x=lab;el(s,'text',{x:lab-8,y:i*H+18,'text-anchor':'end',class:'v'},name(d));
  v.forEach((c,j)=>{const b=w*c/d.total;if(b>0)el(s,'rect',{x,y:i*H+5,width:Math.max(b-2,.5),height:18,fill:P[j][1]});x+=b});
  hit(s,{x:lab,y:i*H,width:w,height:H},name(d),v.map((c,j)=>[P[j][0]+' ('+(100*c/d.total).toFixed(1)+'%)',N(c)]))})}
function bars(id,key){const p=document.getElementById(id),R=D.filter(d=>d[key]!=null);if(!R.length)return empty(p);
 const W=540,H=26,s=el(p,'svg',{viewBox:`0 0 ${W} ${R.length*H+4}`}),w=W-lab-70,m=Math.max(...R.map(d=>d[key]))||1;
 el(s,'line',{x1:lab,x2:lab,y1:0,y2:R.length*H,stroke:'var(--grid)'});
 R.forEach((d,i)=>{const b=Math.max(w*d[key]/m,1),y=i*H+5,r=Math.min(4,b);el(s,'text',{x:lab-8,y:y+13,'text-anchor':'end',class:'v'},name(d));
  el(s,'path',{d:`M${lab} ${y}h${b-r}a${r} ${r} 0 0 1 ${r} ${r}v${16-2*r}a${r} ${r} 0 0 1 ${-r} ${r}h${-(b-r)}z`,fill:d.control?'var(--rest)':'var(--s1)'});
  el(s,'text',{x:lab+b+6,y:y+13,class:'v'},key=='frip'?d[key].toFixed(3):N(d[key]));
  hit(s,{x:lab,y:i*H,width:w+70,height:H},name(d),[[key=='frip'?'FRiP':'peaks',N(d[key])]])})}
function lineCharts(id,key,unit){const root=document.getElementById(id);let any=false;for(const a of [...new Set(D.map(d=>d.assay))]){
 const R=D.filter(d=>d.assay==a&&d[key].length);if(!R.length)continue;any=true;const c=div(root),h=document.createElement('h3');h.textContent=a;c.appendChild(h);
 const col=i=>`var(--s${i%8+1})`;legend(c,R.map((d,i)=>[name(d),col(i)]),true);
 const W=540,H=250,L=44,B=26,s=el(c,'svg',{viewBox:`0 0 ${W} ${H}`}),X=R[0][key].map(p=>p[0]),x0=key=='frag'?0:-2000,x1=key=='frag'?1000:2000;
 const top=Math.max(...R.flatMap(d=>d[key].map(p=>p[1])))||1,e=10**Math.floor(Math.log10(top)),st=[.2,.25,.5,1,2,2.5].map(k=>k*e).find(k=>top/k<=5)||e*2.5,ym=Math.ceil(top/st)*st;
 const sx=v=>L+(W-L-8)*(v-x0)/(x1-x0),sy=v=>H-B-(H-B-8)*v/ym;
 for(let v=0;v<=ym+1e-9;v+=st){el(s,'line',{x1:L,x2:W-8,y1:sy(v),y2:sy(v),stroke:'var(--grid)'});el(s,'text',{x:L-6,y:sy(v)+4,'text-anchor':'end'},String(+v.toFixed(3)))}
 for(let v=x0;v<=x1;v+=(x1-x0)/4)el(s,'text',{x:sx(v),y:H-6,'text-anchor':v==x1?'end':'middle'},v+(v==x1?' bp':''));
 R.forEach((d,i)=>el(s,'polyline',{points:d[key].map(p=>sx(p[0]).toFixed(1)+','+sy(p[1]).toFixed(1)).join(' '),fill:'none',stroke:col(i),'stroke-width':2,'stroke-linejoin':'round'}));
 const cr=el(s,'line',{y1:8,y2:H-B,stroke:'var(--ink2)',visibility:'hidden'}),r=el(s,'rect',{x:L,y:0,width:W-L-8,height:H-B,class:'hit',tabindex:0,role:'img','aria-label':a+' line chart; use left and right arrow keys to read values'});let k=0;
 const at=ev=>{cr.setAttribute('x1',sx(X[k]));cr.setAttribute('x2',sx(X[k]));cr.setAttribute('visibility','visible');show(ev,X[k]+' bp',R.map(d=>[d.id,d[key][k][1].toFixed(2)+unit]))};
 r.addEventListener('pointermove',ev=>{const q=s.getBoundingClientRect(),v=x0+((ev.clientX-q.left)*W/q.width-L)/(W-L-8)*(x1-x0);k=X.reduce((b,x,i)=>Math.abs(x-v)<Math.abs(X[b]-v)?i:b,0);at(ev)});
 r.addEventListener('focus',at);r.addEventListener('keydown',ev=>{const s1={ArrowLeft:-1,ArrowRight:1}[ev.key];if(s1){k=Math.max(0,Math.min(X.length-1,k+s1));ev.preventDefault();at(ev)}});
 for(const v of ['pointerleave','blur'])r.addEventListener(v,()=>{hide();cr.setAttribute('visibility','hidden')})}
 if(!any)empty(root)}
reads();bars('frip','frip');bars('peaks','peaks');lineCharts('frag','frag','%');lineCharts('tss','tss','×');
</script></body></html>
"""

if __name__ == "__main__":
    main()

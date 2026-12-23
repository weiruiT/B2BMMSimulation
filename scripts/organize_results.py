"""Read-only historical inventory and relative-link result views.

The source layout is intentionally preserved because historical manifests,
receipts and production recovery contain absolute and run-ID paths.
Directories under 09_analysis_delivery are navigation only.
"""
from collections import Counter, defaultdict
import argparse
import csv
import gzip
import hashlib
import html
import json
import os
from pathlib import Path
import sys
from urllib.parse import quote

PROJECT = Path(__file__).resolve().parents[1]
SOURCE = PROJECT/"results"
VIEW = SOURCE/"09_analysis_delivery"


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def sha(path):
    h=hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda:f.read(1024*1024),b""):
            h.update(block)
    return h.hexdigest()


def write_csv(path, data, fields=None):
    data=list(data)
    with path.open("x",encoding="utf-8-sig",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields or list(data[0]))
        w.writeheader()
        w.writerows(data)


def size_text(n):
    for unit,scale in (("GiB",1024**3),("MiB",1024**2),("KiB",1024)):
        if n>=scale:
            return f"{n/scale:.2f} {unit}"
    return f"{n} B"


def file_kind(p):
    if p.suffix==".root": return "ROOT"
    if p.suffix==".csv": return "CSV"
    if p.suffix.lower() in (".png",".svg",".pdf",".jpg",".jpeg",".gif"): return "figures"
    if p.suffix in (".log",): return "logs"
    if p.suffix==".json": return "JSON"
    if "build" in p.parts or any(s.startswith("build-") or s=="build2" for s in p.parts): return "build_other"
    return "other"


def snapshot(output=None):
    """Walk each existing source category without following directory links.
    File stat identity is recorded for every original path. No raw file is read
    into memory in this pass and no source content is modified.
    """
    aggregate=defaultdict(Counter)
    directories=[]
    fingerprint=hashlib.sha256()
    files=0
    total=0
    writer=None
    if output:
        handle=gzip.open(output,"xt",encoding="utf-8",newline="")
        writer=csv.writer(handle)
        writer.writerow(("path","type","logical_bytes","mtime_ns","device","inode","link_target"))
    try:
        for base,dirs,names in os.walk(SOURCE,followlinks=False):
            dirs.sort()
            names.sort()
            if Path(base)==SOURCE:
                dirs[:]=[d for d in dirs if d!="09_analysis_delivery"]
                # The navigation README is the one intentional source index edit.
                names=[n for n in names if n!="README.md"]
            for d in dirs:
                p=Path(base)/d
                if not p.is_symlink():
                    directories.append(str(p.relative_to(SOURCE)))
            for name in sorted(names+[d for d in dirs if (Path(base)/d).is_symlink()]):
                p=Path(base)/name
                rel=p.relative_to(SOURCE)
                st=p.lstat()
                link=p.is_symlink()
                entry=(str(rel),"symlink" if link else "file",st.st_size,st.st_mtime_ns,
                       st.st_dev,st.st_ino,os.readlink(p) if link else "")
                fingerprint.update((json.dumps(entry,ensure_ascii=False)+"\n").encode())
                if writer: writer.writerow(entry)
                files+=1
                n=0 if link else st.st_size
                total+=n
                keys=[rel.parts[0]]
                if len(rel.parts)>1: keys.append("/".join(rel.parts[:2]))
                for key in keys:
                    a=aggregate[key]
                    a["entries"]+=1
                    a["symlinks"]+=int(link)
                    a["logical_bytes"]+=n
                    a[file_kind(rel)+"_bytes"]+=n
    finally:
        if output: handle.close()
    for directory in sorted(directories):
        fingerprint.update(("directory:"+directory+"\n").encode())
    return dict(files=files,directories=len(directories),logical_bytes=total,
                stat_sha256=fingerprint.hexdigest()), aggregate, directories


def recorded_status(p):
    for name in ("run_status.json","status.json","results.json","manifest.json"):
        f=p/name
        if f.is_file():
            try:
                d=read(f)
                if "status" in d: return str(d["status"]),name
                if "complete" in d: return ("complete" if d["complete"] else "incomplete"),name
            except (OSError,ValueError): return "metadata_error",name
    return "no_top_level_status",""


def group_for(category,name):
    if category=="01_field_validation": return "01_reference/01_field"
    if category=="02_gas_transport":
        return "01_reference/02_gas" if name.startswith("phase2_gas_") else "04_verification/02_gas_validation"
    if category=="03_single_electron":
        if name.startswith(("h32","woven")): return "03_exploratory/01_H32"
        if name.startswith(("phase02_ref","phase2_ref","phase2_single_comparison")): return "01_reference/04_single_electron"
        return "04_verification/03_single_electron_history"
    if category=="04_primary_ionisation":
        if name.startswith(("h32","woven")): return "03_exploratory/01_H32"
        if "smoke" in name or "check" in name: return "04_verification/04_HEED_smoke"
        if name=="history": return "04_verification/04_HEED_history"
        if any(x in name for x in ("_ab2_","_ab35_","_a2_","_a35_","_b_fixed_")):
            return "03_exploratory/03_HEED_other_geometry_or_beam"
        return "01_reference/03_primary_ionisation"
    if category=="05_muon_response":
        if name.startswith(("h32","woven")): return "03_exploratory/01_H32"
        if "preliminary" in name: return "03_exploratory/02_preliminary_particle_analysis"
        if name.startswith("psi_pi_minus_") and ("proxy" in name or "cfd" in name):
            return "01_reference/06_electronics"
        if name.startswith(("psi_pi_minus_common","psi_pi_minus_campaign_comparison","psi_pi_minus_event0_comparison")):
            return "01_reference/05_particle_statistics"
        if name=="reference_electron_readout_20261213": return "01_reference/06_electronics"
        if name.startswith("psi_pi_minus_event0_"): return "02_production/01_independent_event0"
        if name=="campaigns": return "02_production/00_manifests"
        return "04_verification/05_particle_history"
    if category=="06_parameter_scans": return "01_reference/07_parameter_scans"
    if category=="07_verification":
        if "h32" in name: return "03_exploratory/01_H32"
        if name.startswith("level1"): return "01_reference/08_Level1"
        if name in ("reference_readout_20261213","iteration3_signal_20261210","iteration1_actual_smoke_20261210"):
            return "01_reference/06_electronics"
        if name in ("ar_ion_proxy_v1","ion_template_v1","phase5_v1"): return "01_reference/09_ion_and_template"
        if name=="response_library_v1": return "04_verification/06_V1"
        if name.startswith(("terminal_progress","relocation","phase02_campaign")):
            return "04_verification/07_workflow"
        return "04_verification/01_baselines"
    if category=="08_response_library": return "01_reference/10_response_library"
    return "04_verification/08_uncategorized"


def alias(target, group, name):
    dest=VIEW/group/name
    if not target.exists():
        return ""
    dest.parent.mkdir(parents=True,exist_ok=True)
    # Never create aliases to generated views, external files or missing paths.
    if not target.resolve().is_relative_to(SOURCE) or target.resolve().is_relative_to(VIEW):
        raise ValueError(f"Unsafe target {target}")
    dest.symlink_to(os.path.relpath(target,dest.parent),target_is_directory=target.is_dir())
    if dest.resolve()!=target.resolve():
        raise ValueError(f"Broken alias {dest}")
    return str(dest.relative_to(VIEW))


def research_scope(category,name,group):
    if "01_H32" in group:
        return "H32 research; FEM/geometry acceptance pending"
    if "02_accepted" in group:
        return "Reference campaign accepted; metadata audit in this inventory"
    if "03_unaccepted" in group or "04_untracked" in group:
        return "Attempt evidence; excluded from accepted physics statistics"
    if category=="08_response_library":
        return "V1 PILOT / PARTIAL"
    if name in ("ion_template_v1","ar_ion_proxy_v1","phase5_v1"):
        return "PARTIAL: offline Ar proxy / reference-plane study"
    if "Level1" in group:
        return "PARTIAL: Level 1 approximate response"
    if "electronics" in group:
        return "PARTIAL: ideal readout or collection proxy"
    if "04_verification" in group:
        return "Historical evidence; see original acceptance logs"
    return "Source/analysis; specific physics scope in original metadata"


def make_html(path,records,campaign):
    def h(x): return html.escape(str(x),quote=True)
    def url(x): return quote(os.path.relpath(SOURCE/x,path.parent),safe="/")
    rows_html=[]
    for r in records:
        rows_html.append("<tr data-group='"+h(r["group"].split("/")[0])+"'><td>"+h(r["group"])+
          "</td><td><a href='"+url(r["path"])+"/'>"+h(r["path"])+"</a></td><td>"+h(r["status"])+
          "</td><td>"+h(r["state_source"])+"</td><td data-size='"+str(r["logical_bytes"])+"'>"+
          size_text(r["logical_bytes"])+"</td><td>"+str(r["entries"])+"</td><td>"+h(r["research_scope"])+"</td></tr>")
    page="""<!doctype html><html lang="zh-CN"><meta charset="utf-8">
<title>B2BMM 结果导航</title><style>
body{font:14px/1.55 system-ui,sans-serif;color:#17324a;background:#f7fafc;margin:28px}
h1{font-size:25px}a{color:#09638d}input,select{font:inherit;padding:8px;border:1px solid #b9c9d2;border-radius:6px}
table{border-collapse:collapse;background:white;width:100%;margin-top:14px}th,td{padding:7px 10px;text-align:left;border-bottom:1px solid #e0e7ed}
th{position:sticky;top:0;background:#e7f0f5;cursor:pointer}td:nth-child(2){overflow-wrap:anywhere}tr[hidden]{display:none}
</style><h1>B2BMM 历史结果目录</h1>
<p>物理原始路径、生产 manifest 和验收数据保持原位。目录链接直接指向历史数据。</p>
<p><a href="README.md">研究导航</a>　<a href="00_inventory/run_inventory.csv">完整运行目录 CSV</a>　<a href="00_inventory/campaign_tasks.csv">生产任务 CSV</a></p>
<input id="q" placeholder="搜索 event、run ID、H32、状态" size="36">
<select id="g"><option value="">全部类别</option><option value="01_reference">Reference 与 V1</option>
<option value="02_production">生产任务</option><option value="03_exploratory">探索性研究</option>
<option value="04_verification">验收与历史</option></select> <span id="n"></span>
<table><thead><tr><th>类别</th><th>原路径</th><th>记录状态</th><th>状态来源</th><th id="sort">大小 ↕</th><th>文件条目</th><th>研究范围</th></tr></thead><tbody>"""
    page+="".join(rows_html)+"""</tbody></table><script>
const q=document.getElementById('q'),g=document.getElementById('g'),n=document.getElementById('n');
const body=document.querySelector('tbody');function filter(){let k=q.value.toLowerCase(),c=0;
for(const r of body.rows){r.hidden=!(r.textContent.toLowerCase().includes(k)&&(!g.value||r.dataset.group===g.value));if(!r.hidden)c++}
n.textContent=c+' 个目录'}q.oninput=g.onchange=filter;filter();let asc=false;
document.getElementById('sort').onclick=()=>{asc=!asc;Array.from(body.rows).sort((a,b)=>(Number(a.cells[4].dataset.size)-Number(b.cells[4].dataset.size))*(asc?1:-1)).forEach(r=>body.appendChild(r))};
</script></html>"""
    path.write_text(page,encoding="utf-8")


def create(out):
    if out.resolve()!=VIEW.resolve():
        raise ValueError("Output must be results/09_analysis_delivery")
    inv=out/"00_inventory"
    inv.mkdir(parents=True,exist_ok=True)
    before,stats,dirs=snapshot(inv/"file_inventory.csv.gz")
    (inv/"before.json").write_text(json.dumps(before,indent=2),encoding="utf-8")
    campaign=read(inv/"campaign_audit/campaign_status.json")
    manifest=SOURCE/"05_muon_response/campaigns/psi_pi_minus_2000_20261205/campaign.json"
    plan=read(manifest)
    manifest_sha=sha(manifest)
    attempts={r["run_id"]:r for r in campaign["attempts"]}
    rows_out=[]
    # Build one row per original top-level run directory and physical links.
    for rel in sorted(d for d in dirs if len(Path(d).parts)==2):
        p=SOURCE/rel
        category,name=Path(rel).parts
        a=stats[rel]
        status,source=recorded_status(p)
        group=group_for(category,name)
        if category=="05_muon_response" and name in attempts:
            attempt=attempts[name]
            if attempt["accepted"]:
                status="accepted_by_manifest"
                group=f"02_production/02_accepted/{attempt['case']}/{attempt['event']//100*100:04d}-{attempt['event']//100*100+99:04d}"
            else:
                status=attempt["observed_status"]
                reason=attempt.get("failure_reason") or status
                reason="".join(c if c.isalnum() or c in "_-" else "_" for c in reason)
                group=f"02_production/03_unaccepted/{reason}"
            source="campaign.json + status audit"
        elif category=="05_muon_response" and name.startswith(plan["campaign"]+"_") and name not in attempts:
            group="02_production/04_untracked"
            status="untracked_"+status
        # Canonical names remain in the original directory. Prefix view aliases
        # with category/event so recurring run IDs are never allocated from views.
        shown=alias(p,group,category[:2]+"_"+name)
        rows_out.append(dict(path=rel,group=group,status=status,state_source=source,
                        entries=a["entries"],logical_bytes=a["logical_bytes"],symlinks=a["symlinks"],
                        ROOT_bytes=a["ROOT_bytes"],CSV_bytes=a["CSV_bytes"],JSON_bytes=a["JSON_bytes"],
                        figures_bytes=a["figures_bytes"],build_other_bytes=a["build_other_bytes"],
                        research_scope=research_scope(category,name,group),view=shown))
    # Nested scans and history runs are recorded separately to avoid double
    # counting them in the top-level inventory totals.
    nested=[]
    for rel in sorted(dirs):
        p=SOURCE/rel
        if len(Path(rel).parts)>2 and (p/"run_status.json").is_file():
            status,_=recorded_status(p)
            nested.append(dict(path=rel,status=status))
    write_csv(inv/"nested_runs.csv",nested,["path","status"])
    write_csv(inv/"run_inventory.csv",rows_out)
    write_csv(inv/"category_inventory.csv",
              [dict(category=k,**{f:stats[k][f] for f in
                 ("entries","logical_bytes","symlinks","ROOT_bytes","CSV_bytes","JSON_bytes","figures_bytes","build_other_bytes")})
               for k in sorted(stats) if "/" not in k])
    tasks=[]
    for t in plan["tasks"]:
        acc=t["accepted_run"]
        accepted_path=Path(acc) if acc else None
        tasks.append(dict(event=t["start_event"],events=t["events"],case=t["case"],
                accepted=bool(acc),accepted_path=acc or "",accepted_exists=bool(acc and accepted_path.is_dir()),
                attempts=len(t["attempts"]),last_run=t["attempts"][-1]["run_id"] if t["attempts"] else "",
                last_status=t["attempts"][-1]["status"] if t["attempts"] else "not_started"))
    write_csv(inv/"campaign_tasks.csv",tasks)
    write_csv(inv/"pending_tasks.csv",[r for r in tasks if not r["accepted"]],list(tasks[0]))
    for path,name in ((SOURCE/"07_verification/ion_template_v1/manual","ion_template_formal"),
                      (SOURCE/"07_verification/phase5_v1/manual","drift_reference_manual"),
                      (SOURCE/"08_response_library/reference_v1_primary_plan.json","HEED_angle_plan")):
        alias(path,"02_production/05_pending_plans",name)
    # Include the HEED-angle plan in the library view.
    alias(SOURCE/"08_response_library/reference_v1_primary_plan.json","01_reference/10_response_library","HEED_angle_plan.json")
    # Dangling aliases are a failure. The original file and directory fingerprint
    # must remain identical after building the views.
    links=[p for p in out.rglob("*") if p.is_symlink()]
    for p in links:
        if not p.exists() or not p.resolve().is_relative_to(SOURCE):
            raise ValueError(f"Invalid navigation target: {p}")
    after,_,_=snapshot()
    if before!=after or manifest_sha!=sha(manifest):
        raise ValueError("Historical directory or production manifest changed during inventory")
    grouped=Counter(r["group"].split("/")[0] for r in rows_out)
    counts=Counter(r["status"] for r in rows_out)
    summary=dict(before=before,after=after,source_stat_equal=True,manifest_sha256=manifest_sha,
                 aliases=len(links),top_level_runs=len(rows_out),nested_runs=len(nested),
                 groups=dict(grouped),recorded_status=dict(counts))
    (inv/"summary.json").write_text(json.dumps(summary,indent=2,ensure_ascii=False),encoding="utf-8")
    make_html(out/"index.html",rows_out,campaign)
    print(json.dumps(summary,ensure_ascii=False))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=VIEW)
    args=parser.parse_args()
    create(args.output)

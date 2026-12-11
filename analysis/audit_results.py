#!/usr/bin/env python3
"""Read-only catalog of real result ROOT/CSV/JSON files. Never repair data in place."""
import argparse
import csv
import json
import math
from pathlib import Path
from collections import Counter
import sys
import numpy as np
import ROOT
from phase2_common import read_json,write_json,sha

PROJECT=Path(__file__).resolve().parents[1]
ROOT.gROOT.SetBatch(True)

TABLES={
    "GasTransport":"csv/gas_transport.csv",
    "PrimaryEvents":"csv/primary_events.csv","PrimaryClusters":"csv/primary_clusters.csv",
    "PrimaryElectrons":"csv/primary_electrons.csv","Intercluster":"csv/intercluster.csv",
    "PrimaryPaired":"csv/primary_paired.csv","ElectronTransport":"csv/electron_transport.csv",
    "MuonEvents":"csv/muon_events.csv","MuonPaired":"csv/muon_paired.csv",
    "CollectedArrivals":"csv/collected_arrivals.csv","ElectronEndpoints":"csv/electron_endpoints.csv",
    "ParticlePairTiming":"csv/particle_pair_timing.csv","MuonComparison":"muon_comparison.csv",
    "ScanSummary":"scan_summary.csv","FieldGrid":"field_grid.csv","PeriodicChecks":"periodic_checks.csv",
    "ReferenceEvents":"reference_events.csv","ScanPhysics":"scan_physics.csv",
    "ParticleCaseEvents":"particle_case_events.csv","ParticleCommonPairs":"particle_common_pairs.csv",
}
for s in "AB":
    TABLES.update({f"validation_{s}":f"csv/validation_{s}.csv",
                   f"MeshPlanes{s}":f"csv/validation_{s}.csv.mesh_planes.csv",
                   f"Ionisations{s}":f"csv/validation_{s}.csv.ionisations.csv",
                   f"IonisationSummary{s}":f"csv/ionisation_summary_{s}.csv"})

STATS_FIELDS={"n_collected","ne","ni","n_endpoints","n_clusters","n_electrons","n_primary",
              "n_inside","n_transported","n_primary_pre","n_primary_post","pre_eligible","post_eligible",
              "primary_pre","primary_post","descendants_post","any_post","post_yield","collected",
              "t_first_ns","first_anode_ns","charge_centroid_ns","drift_time_ns","t_ns",
              "effective_gain","energy_transfer_eV","path_length_cm","n_ion_amp",
              "A_clusters","B_clusters","A_electrons","B_electrons","axis_value",
              "mean_effective_gain","collection_numerator","collection_denominator","both_collected",
              "gain_mean","ne_mean","collection_n","collection_d","post_n","post_d","charge_magnitude_fC",
              "A_charge_fC","B_charge_fC","A_first_ns","B_first_ns","first_min_ns","first_avg_ns"}
DESCRIPTIONS={
    "event":"运行内入射/注入事例索引","side":"物理 A/B 面或联合范围","seed":"随机数流种子",
    "side_seed":"单面 HEED 随机种子","cluster":"该面该事例中的团簇索引",
    "electron":"团簇内初级电子索引","initial_electron_id":"注入初级电子索引",
    "endpoint":"原生电子轨迹端点索引，不等同初级 ID","ionisation":"该雪崩电离回调索引",
    "ne":"Garfield++ 原生雪崩电子计数，不等同收集","ni":"Garfield++ 原生离子计数",
    "n_endpoints":"原生电子轨迹终点数（含未收集）","n_collected":"满足阳极收集判据的电子数",
    "collected":"阳极收集判据 0/1","status":"Garfield++ 原生状态码",
    "primary_status":"初级轨迹终止状态，-999 表示未输运","primary_loss_type":"初级损失分类（推断网丝需标明）",
    "n_clusters":"HEED 电离团簇数","n_electrons":"HEED 最终导电电子数",
    "n_primary":"冻结源导电电子数（含未输运）","n_inside":"位于指定气体板层内的初级电子数",
    "n_transported":"实际接受进入连续微观输运的源电子数","transported":"该初级电子实际输运 0/1",
    "pre_eligible":"初级电子出生于 pre 面上游","post_eligible":"初级电子出生于 post 面上游",
    "primary_pre":"初级电子首次正向通过 pre 面","primary_post":"初级电子首次正向通过 post 面",
    "primary_reached_pre":"初级电子首次正向通过 pre 面","primary_reached_post":"初级电子首次正向通过 post 面",
    "descendants_post":"从 post 上游出生并首次正向穿越的子代数",
    "descendants_crossed_post":"从 post 上游出生且穿越的子代数",
    "descendants_born_downstream":"post 下游出生的子代，不计穿越",
    "descendants_born_downstream_post":"post 下游出生的子代，不计穿越",
    "any_post":"至少一条同属初级雪崩谱系的轨迹穿越 post",
    "post_yield":"初级穿越标记加子代穿越数（不是概率）",
    "n_lineage_post_seeds":"至少有一条谱系轨迹通过的源初级数",
    "effective_gain":"每次单初级注入的阳极收集数（含零）","gain_per_primary":"收集数除以源初级数（零分母缺失）",
    "energy_transfer_eV":"HEED 虚光子转移能量，非已校准局域沉积",
    "secondary_energy_eV":"HEED cluster.extra 次级能量字段",
    "in_drift":"导电电子是否处于独立漂移气体板层",
    "region":"相对物理网丝包络的电离区域","active":"该面是否物理供电",
    "both_collected":"同一事件 A/B 均有阳极收集，0/1",
    "case":"物理开关或 AB 投影分析范围","start_mode":"初级电子注入模式",
    "offset_um":"pre/post 面距真实网丝包络的诊断偏移",
    "is_gas":"原生有效气体旗标","field_status":"Garfield++ 插值状态",
    "magboltz_collision_units":"请求的 10^7 碰撞单位，非确切总数",
    "arrival_rms_ns":"一次事件/单初级全部收集终点时间的总体中心 RMS",
    "anode_time_spread_ns":"一次雪崩内收集时间的总体中心 RMS",
    "charge_centroid_ns":"收集电荷幅值加权到达时间，非电子学定时",
    "seed_elapsed_s":"该初级输运及端点写入的实测墙钟秒",
    "primary_end_x_cm":"初级原生轨迹终点全局 x；未输运为 NaN",
    "primary_end_y_cm":"初级原生轨迹终点全局 y；未输运为 NaN",
    "primary_end_z_cm":"初级原生轨迹终点全局 z；未输运为 NaN",
    "primary_end_t_ns":"初级原生轨迹绝对终止时刻；未输运为 NaN",
    "gain_mean":"该扫描点 N_collected 的全注入均值，含零",
    "gain_sem":"该扫描点全注入增益均值的标准误",
    "ne_mean":"该扫描点原生雪崩电子计数的全注入均值",
    "Eamp_over_Ed":"HV/几何放大间隙/名义 Ed，不是孔内实际场之比",
    "first_min_ns":"双侧均有收集时，两面最早阳极时刻的 min",
    "first_avg_ns":"双侧均有收集时，两面最早阳极时刻的算术平均",
    "centroid_min_ns":"双侧均有收集时，两面收集时间重心的 min",
    "centroid_avg_ns":"双侧均有收集时，两面收集时间重心的算术平均",
    "first_ns":"该侧最早收集时刻",
    "centroid_ns":"该侧收集电子到达时间重心",
    "collection_n":"全注入中有阳极收集的事件数",
    "collection_d":"全部注入数（含零）",
    "post_n":"初级电子首穿 post 统计面的数目",
    "post_d":"初始位置在 post 上游的适用分母",
    "t_first_ns":"有收集时最早阳极到达；否则 NaN",
    "t_mean_ns":"有收集时阳极到达均值；否则 NaN",
    "t_last_ns":"有收集时最晚阳极到达；否则 NaN",
    "drift_velocity_cm_per_ns":"匀强场 swarm 漂移速率",
    "longitudinal_diffusion_sqrt_cm":"纵向扩散空间尺度系数，sigma=D sqrt(L)",
    "transverse_diffusion_sqrt_cm":"横向扩散空间尺度系数，sigma=D sqrt(L)",
    "townsend_per_cm":"匀强场 Townsend 电离系数 alpha",
    "attachment_per_cm":"匀强场附着系数 eta",
    "effective_townsend_per_cm":"alpha-eta，不是实际非均匀孔增益",
}

def unit(k):
    for suffix,u in (("_eV_per_cm","eV/cm"),("_cm_per_ns","cm/ns"),("_V_per_cm","V/cm"),("_Vcm","V/cm"),
                     ("_sqrt_cm","sqrt(cm)"),("_per_cm","1/cm"),("_cm","cm"),("_um","um"),("_ns","ns"),
                     ("_fC","fC"),("_eV","eV"),("_V","V"),("_pct","%"),("_s","s")):
        if k.endswith(suffix):return u
    return "dimensionless / index"

def describe(k):
    if k in DESCRIPTIONS:return DESCRIPTIONS[k]
    if k.startswith(("A_","B_","joint_")):
        a,b=k.split("_",1);return a+" 范围："+describe(b)
    if "placeholder" in k:return "HEED delta transport 模式下未填充占位，不作物理初态"
    if k.startswith(("n_ion_","n_drift","n_mesh","n_amplification","n_outside")):return "指定区域实际电离回调数"
    if "error_pct" in k:return "Magboltz 原生相对 Monte Carlo 误差；不可用为 NaN"
    if "wilson" in k:return "二项概率 Wilson 95% 区间端点"
    if "numerator" in k:return "所命名效率的实际分子计数"
    if "denominator" in k:return "所命名效率的实际适用分母计数"
    if "nearest" in k:return "距本面 Mesh 外包络最近的簇/导电电子距离或匀强场名义时间"
    if "bracket" in k:return "首次穿越线性插值的相邻步进时间夹区宽度"
    if "time" in k or k.endswith("_ns"):return "所命名的绝对时刻、相对时间差或时间统计；缺失为 NaN"
    if k.endswith("_cm"):return "所命名的全局坐标、沿径迹距离或局部漂移深度；见坐标约定"
    if k.endswith("_fC"):return "收集电子电荷幅值；非感应信号"
    if k.endswith(("_V","_Vcm","_V_per_cm")):return "所命名的电势/场分量或名义供电条件"
    if "gain" in k:return "所命名的增益或其样本统计；须核对条件及分母"
    return "由树/分支名与该运行 metadata 确定；参见 data_schema.md（未进一步推断）"

def equal(a,b):
    try:
        x=float(a);y=float(b)
        return x==y or math.isnan(x) and math.isnan(y)
    except (ValueError,TypeError):return str(a)==str(b)

def crosscheck(t,path):
    n=t.GetEntries(); branches={b.GetName() for b in t.GetListOfBranches()}
    selected=set(range(min(3,n)))|{n//2,n-1} if n else set()
    samples={}; accumulation={};count=0;by_side={}
    with path.open(newline="") as f:
        reader=csv.DictReader(f)
        common=branches & set(reader.fieldnames)
        fields=sorted(common & STATS_FIELDS)
        accumulation={k:[0,0.,0] for k in fields}
        for i,r in enumerate(reader):
            if i in selected:samples[i]=r
            side=r.get("side")
            group=by_side.setdefault(side,{"rows":0,"fields":{k:[0,0.,0] for k in fields}}) if side is not None else None
            if group is not None:group["rows"]+=1
            for k in fields:
                if r[k]!="":
                    v=float(r[k])
                    if math.isfinite(v):
                        accumulation[k][0]+=1;accumulation[k][1]+=v;accumulation[k][2]+=int(v>0.)
                        if group is not None:
                            g=group["fields"][k];g[0]+=1;g[1]+=v;g[2]+=int(v>0.)
            count+=1
    if count!=n:raise ValueError(f"CSV rows {count} != ROOT {n}: {path}")
    for i,r in samples.items():
        t.GetEntry(i)
        for k in common:
            # Legacy ROOT missing integers are -1, missing doubles NaN.
            v=getattr(t,k);expected=r[k]
            if expected=="":
                if float(v)!=-1 and not math.isnan(float(v)):raise ValueError(f"missing value mismatch {path}/{i}/{k}")
            elif not equal(v,expected):
                # old ROOT uses Float_t for some fields; accepted exact-ish
                # storage precision, not a physics tolerance.
                try:ok=math.isclose(float(v),float(expected),rel_tol=1e-7,abs_tol=1e-12)
                except (TypeError,ValueError):ok=False
                if not ok:raise ValueError(f"sample mismatch {path}/{i}/{k}: {v}/{expected}")
    details={}
    if fields:
        data=ROOT.RDataFrame(t).AsNumpy(fields)
        for k in fields:
            values=np.asarray(data[k],dtype=float);values=values[np.isfinite(values)]
            # For nullable scan branches, ROOT encodes unavailable integer
            # entries as -1; do not count those as data.
            if k.startswith(("collection_","drift_survival_","conditional_mesh_","total_primary_")) and accumulation[k][0]<n:
                values=values[values!=-1]
            expected_n,expected_sum,positive=accumulation[k]
            actual_sum=float(np.sum(values,dtype=np.float64))
            if len(values)!=expected_n or np.count_nonzero(values>0)!=positive or not math.isclose(actual_sum,expected_sum,rel_tol=2e-7,abs_tol=1e-7):
                raise ValueError(f"aggregate mismatch {path}/{k}: {len(values)}/{actual_sum} vs {expected_n}/{expected_sum}")
            details[k]={"valid":len(values),"sum":actual_sum,"positive":positive}
    return {"csv":str(path.relative_to(PROJECT)),"entries":n,"sampled_rows":len(samples),"aggregate":details,"by_side_csv":by_side}

def check_summary(run,name,check):
    """Independent CSV/ROOT totals against the corresponding published JSON."""
    def close(a,b):return math.isclose(a,b,rel_tol=1e-10,abs_tol=1e-10)
    if name.startswith("validation_") and (run/"summary.json").is_file():
        q=read_json(run/"summary.json")[name];g=check["aggregate"]["n_collected"]
        if check["entries"]!=q["events"] or g["positive"]!=q["events_with_collected_charge"] or not close(g["sum"]/q["events"],q["mean_collected_electrons_per_injected_electron"]):
            raise ValueError("Single-electron JSON count/gain mismatch")
        return "events, nonzero collection and all-injection mean gain"
    if name=="GasTransport" and (run/"gas_transport_summary.json").is_file():
        q=read_json(run/"gas_transport_summary.json")
        if check["entries"]!=q["point_count"]:raise ValueError("Gas point count mismatch")
        return "field point count"
    if name=="PrimaryEvents" and (run/"primary_summary.json").is_file():
        q=read_json(run/"primary_summary.json")["sides"]
        for s,g in check["by_side_csv"].items():
            for k in ("n_clusters","n_electrons"):
                n,v,_=g["fields"][k];t=q[s]["statistics"][k]
                if n!=t["n"] or not close(v/n,t["mean"]):raise ValueError("HEED JSON event count/mean mismatch")
        return "A/B event counts and mean clusters/conduction electrons"
    if name=="MuonEvents" and (run/"muon_summary.json").is_file():
        q=read_json(run/"muon_summary.json")["scopes"]
        for s,g in check["by_side_csv"].items():
            if g["rows"]!=q[s]["events"]:raise ValueError("Particle event total mismatch")
            for k in ("n_primary","n_collected","ne","ni","n_endpoints"):
                if not close(g["fields"][k][1],q[s]["totals"][k]):raise ValueError("Particle event total mismatch "+k)
        return "event count, source electrons, library counts, endpoints and actual collection"
    return None

def run_dir(path):
    return path.parent.parent if path.parent.name=="root" else path.parent

def audit(out):
    out.mkdir(parents=True,exist_ok=False)
    result={"scope":"current result tree; archived superseded runs indexed by existing catalog; no old output overwritten","runs":[],"root_files":[],"errors":[]}
    base=PROJECT/"results"; dictionary={}
    for status_path in sorted(base.rglob("run_status.json")):
        if "build" in status_path.parts:continue
        run=status_path.parent;status=read_json(status_path)
        params=read_json(run/"run_parameters.json") if (run/"run_parameters.json").exists() else {}
        result["runs"].append({"path":str(run.relative_to(PROJECT)),"status":status,"scope":params.get("scope"),"gas":params.get("gas"),"field_settings":params.get("field_settings"),
                               "seed":params.get("seed",params.get("seeds",params.get("arguments"))),"source":params.get("primary_run"),"parent":params.get("parent_run"),
                               "csv":sorted(p.name for p in (run/"csv").glob("*.csv")),"json":sorted(p.name for p in run.glob("*.json")),"logs":sorted(p.name for p in (run/"logs").glob("*"))})
    for path in sorted(base.rglob("*.root")):
        run=run_dir(path)
        if "build" in path.parts or out in path.parents:continue
        if (run/"run_status.json").is_file() and read_json(run/"run_status.json").get("status")=="running":continue
        record={"path":str(path.relative_to(PROJECT)),"bytes":path.stat().st_size,"objects":[]}
        try:
            f=ROOT.TFile.Open(str(path))
            if not f or f.IsZombie():raise ValueError("Cannot open ROOT file")
            for key in f.GetListOfKeys():
                obj=f.Get(key.GetName())
                item={"name":key.GetName(),"class":key.GetClassName()}
                if obj.InheritsFrom("TTree"):
                    item["entries"]=obj.GetEntries()
                    item["branches"]=[]
                    for b in obj.GetListOfBranches():
                        name=b.GetName();leaf=b.GetLeaf(name)
                        typ=b.GetClassName() or (leaf.GetTypeName() if leaf else "unknown")
                        description={"branch":name,"type":typ,"unit":unit(name),"meaning":describe(name)}
                        item["branches"].append(description);dictionary[(name,typ)]=description
                    csv_path=run/TABLES.get(item["name"],"__no_table__")
                    if item["name"] in ("FieldGrid","PeriodicChecks") and not csv_path.is_file() and (run/"plot_index.json").is_file():
                        csv_path=Path(read_json(run/"plot_index.json")["source"])/TABLES[item["name"]]
                    if csv_path.is_file():
                        item["check"]=crosscheck(obj,csv_path)
                        item["check"]["json_summary_check"]=check_summary(run,item["name"],item["check"])
                    elif item["name"]=="heed_paired" and (run/"csv/heed_events.csv").exists():
                        with (run/"csv/heed_events.csv").open() as stream:count=sum(1 for _ in csv.DictReader(stream))
                        if count!=2*obj.GetEntries():raise ValueError("Legacy paired HEED count mismatch")
                        item["check"]={"paired_side_rows":count,"entries":obj.GetEntries(),"note":"Legacy value checks separately in fixed-seed regression"}
                    else:item["check"]={"status":"unmapped","note":"object indexed; no matching CSV schema"}
                record["objects"].append(item)
            f.Close()
        except Exception as exc:
            record["error"]=str(exc);result["errors"].append({"path":record["path"],"error":str(exc)})
        result["root_files"].append(record)
        if len(result["root_files"])%10==0: print("Audited",len(result["root_files"]),"ROOT files",flush=True)
    write_json(out/"result_index.json",result)
    with (out/"branch_dictionary.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=("branch","type","unit","meaning"));w.writeheader();w.writerows(dictionary[k] for k in sorted(dictionary))
    with (out/"result_index.md").open("w",encoding="utf-8") as f:
        f.write("# 实际结果目录审计\n\n旧路径和原始文件保持不变。详见 result_index.json 和 branch_dictionary.csv。\n\n")
        f.write("| ROOT 文件 | 对象/树及条目数 | 检查 |\n|---|---|---|\n")
        for r in result["root_files"]:
            objects="; ".join(o["name"]+(" ("+str(o["entries"])+")" if "entries" in o else " ["+o["class"]+"]") for o in r["objects"])
            f.write(f"| {r['path']} | {objects} | {'ERROR: '+r['error'] if 'error' in r else 'opened; see JSON for cross-check'} |\n")
        f.write("\n## 运行状态\n\n")
        counts=Counter(r["status"].get("status","unknown") for r in result["runs"])
        f.write(str(dict(counts))+"\n")
        f.write(f"ROOT files: {len(result['root_files'])}; errors: {len(result['errors'])}.\n")
    print("ROOT files:",len(result["root_files"]),"runs:",len(result["runs"]),"errors:",len(result["errors"]))
    return result

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--output",type=Path,required=True);a=p.parse_args()
    report=audit(a.output)
    sys.exit(bool(report["errors"]))

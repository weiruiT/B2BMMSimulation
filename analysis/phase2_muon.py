#!/usr/bin/env python3
"""Join frozen HEED events to continuous single-seed avalanches.

All timing estimates are intrinsic gas-transport observables on the common
incoming muon clock. Every source event is retained even without ionisation.
"""
import argparse
import csv
import math
import os
import sys
from collections import defaultdict,Counter
from pathlib import Path
from phase2_common import rows,read_json,write_json,sha,stats,wilson,covariances,save_root,plot_distributions,resolve_existing
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from config.defaults import read_defaults

MISSING=math.nan
TIMES=("nearest_cluster_nominal_time_ns","first_pre_ns","first_post_ns","first_ionisation_ns","first_amp_ns","first_anode_ns","mean_anode_ns","last_anode_ns","charge_centroid_ns","arrival_rms_ns")
COUNTS=("n_clusters","n_primary","n_inside","n_transported","n_pre_eligible","n_post_eligible","n_primary_pre","n_primary_post","n_lineage_post_seeds","n_descendants_post","n_post_yield","ne","ni","n_endpoints","n_collected","n_ion_drift","n_ion_mesh","n_ion_amp","n_ion_outside")


def completed(run):
    if read_json(run/"run_status.json")["status"]!="completed": raise ValueError(f"Incomplete source {run}")
    return read_json(run/"run_parameters.json")


def prepare(run,primary,gas_run,basis,start,count,sides,seed):
    primary=resolve_existing(primary);gas_run=resolve_existing(gas_run);basis=basis.resolve(strict=True)
    pm=completed(primary);gm=completed(gas_run);cfg=read_json(primary/"primary_settings.json")
    if start<0 or count<1 or start+count>cfg["events"] or any(s not in cfg["sides"] for s in sides) or seed<1 or seed>2**32-1:
        raise ValueError("Source event range, active sides or seed invalid")
    geom=read_json(run/"case/config.json"); g=geom["geometry"]
    for s in cfg["sides"]:
        if not math.isclose(cfg[f"gap_{s.lower()}_cm"],g[f"drift_{s.lower()}_mm"]*.1,abs_tol=1e-12):
            raise ValueError("Gas-only gap does not match validated ANSYS geometry")
    if sha(basis/"geometry.txt")!=pm["reference_geometry_sha256"]: raise ValueError("Source reference geometry hash mismatch")
    d=read_defaults();gas={"composition_percent":{g:d[f"GAS_{g.upper()}_PERCENT"] for g in ("Ar","CO2","CF4")},"temperature_K":d["GAS_TEMPERATURE_K"],"pressure_Torr":d["GAS_PRESSURE_TORR"],"penning_enabled":False}
    if any(any(float(gas[k])!=float(m["gas"][k]) for k in ("temperature_K","pressure_Torr")) or any(gas[k]!=m["gas"][k] for k in ("composition_percent","penning_enabled")) for m in (pm,gm)):
        raise ValueError("HEED, Magboltz and microscopic gas settings mismatch")
    speeds={float(r["electric_field_V_per_cm"]):float(r["drift_velocity_cm_per_ns"]) for r in rows(gas_run/"csv/gas_transport.csv")}
    selected={}
    for s in sides:
        ed=geom[f"side_{s.lower()}"]["edrift_V_cm"]
        if ed not in speeds: raise ValueError(f"Missing actual macro drift coefficient at {ed} V/cm")
        selected[s]=speeds[ed]
    meta={"run_id":run.name,"scope":"muon_intrinsic_response","active_sides":sides,"primary_run":str(primary),"gas_run":str(gas_run),"primary_input_sha256":{p:sha(primary/p) for p in ("primary_settings.json","csv/primary_events.csv","csv/primary_clusters.csv","csv/primary_electrons.csv")},"gas_table_sha256":sha(gas_run/"csv/gas_transport.csv"),"start_event":start,"events":count,"seed":seed,"gas":gas,"field_settings":geom,"drift_velocities_cm_per_ns":selected,"configuration":{"snapshot":"configuration/defaults.env","snapshot_sha256":sha(run/"configuration/defaults.env"),"defaults":d},"source_sha256":{p:sha(p) for p in ("src/muon_response.cc","src/ElectronTransport.hh","src/TransportObservables.hh","src/Simulation.hh","scripts/run_muon_response.sh","config/result_paths.py","analysis/phase2_muon.py","analysis/phase2_common.py","CMakeLists.txt")},"executable_sha256":sha(run/"build/bin/muon_response"),"approximation":"Independent avalanche per HEED conduction electron; no space charge, avalanche interaction or electronics. Absolute muon time shared. Native seed ordering validated per avalanche."}
    meta["timeout_s"]=int(os.environ.get("B2B_TIMEOUT",d["TIMEOUT_S"]))
    meta["raw_arrivals_requested"]=os.environ.get("B2B_MUON_ARRIVALS","1")!="0"
    meta["raw_endpoints_requested"]=os.environ.get("B2B_PARTICLE_ENDPOINTS","0")=="1"
    meta["incident_particle"]={k:cfg.get(k) for k in ("particle","charge_e","mass_eV_c2","momentum_eV_c","beta","theta_deg","phi_deg","anchor_position_mode")}
    # The signed legacy muon default was documented and used by the native
    # source. Do not infer a pion sign from a run name.
    if meta["incident_particle"]["particle"] is None:
        meta["incident_particle"].update(particle="mu-",charge_e=-1)
    write_json(run/"run_parameters.json",meta)


def min_finite(values): return min((v for v in values if math.isfinite(v)),default=MISSING)
def max_finite(values): return max((v for v in values if math.isfinite(v)),default=MISSING)


def combine_arrivals(parts):
    """Combine equal charge electron groups, with population central moments."""
    valid=[p for p in parts if int(p["n_collected"])>0]
    n=sum(int(p["n_collected"]) for p in valid)
    if not n: return dict.fromkeys(("first_anode_ns","mean_anode_ns","last_anode_ns","charge_centroid_ns","arrival_rms_ns"),MISSING)
    mean=math.fsum(int(p["n_collected"])*float(p["mean_anode_ns"]) for p in valid)/n
    variance=math.fsum(int(p["n_collected"])*(float(p["arrival_rms_ns"])**2+(float(p["mean_anode_ns"])-mean)**2) for p in valid)/n
    return {"first_anode_ns":min(float(p["first_anode_ns"]) for p in valid),"mean_anode_ns":mean,"last_anode_ns":max(float(p["last_anode_ns"]) for p in valid),"charge_centroid_ns":mean,"arrival_rms_ns":math.sqrt(max(0.,variance))}


def aggregate_event(event,side,active,source,children,nearest,speed):
    if len(children)!=int(source["n_electrons"]): raise ValueError("Muon initial electrons missing")
    r={"event":event,"side":side,"active":int(active),"n_clusters":int(source["n_clusters"]),"n_primary":int(source["n_electrons"]),"n_inside":int(source["n_inside"])}
    fields={"n_transported":"transported","n_pre_eligible":"pre_eligible","n_post_eligible":"post_eligible","n_primary_pre":"primary_pre","n_primary_post":"primary_post","n_lineage_post_seeds":"any_post","n_descendants_post":"descendants_post","n_post_yield":"post_yield"}
    for k in ("ne","ni","n_endpoints","n_collected","n_ion_drift","n_ion_mesh","n_ion_amp","n_ion_outside"):fields[k]=k
    for k,src in fields.items():r[k]=sum(int(c[src]) for c in children)
    for k in ("first_pre_ns","first_post_ns","first_ionisation_ns","first_amp_ns"):
        r[k]=min_finite(float(c[k]) for c in children)
    r.update(combine_arrivals(children))
    r["nearest_cluster_nominal_elapsed_ns"]=nearest[0]/speed if nearest and speed else MISSING
    r["nearest_cluster_nominal_time_ns"]=nearest[1]+r["nearest_cluster_nominal_elapsed_ns"] if nearest and speed else MISSING
    r["gain_per_primary"]=r["n_collected"]/r["n_primary"] if r["n_primary"] else MISSING
    r["charge_magnitude_fC"]=r["n_collected"]*1.602176487e-4
    r["max_single_seed_collected"]=max((int(x["n_collected"]) for x in children),default=0)
    r["nearest_cluster_distance_cm"]=nearest[0] if nearest else MISSING
    r["seed_elapsed_s"]=math.fsum(float(c["seed_elapsed_s"]) for c in children) if all("seed_elapsed_s" in c for c in children) else MISSING
    return r


def combine_event(event,parts):
    """Joint response of the physically active sides, even if one is empty."""
    r={"event":event,"side":"joint","active":1}
    for k in COUNTS:r[k]=sum(x[k] for x in parts)
    for k in ("nearest_cluster_nominal_time_ns","first_pre_ns","first_post_ns","first_ionisation_ns","first_amp_ns"):
        r[k]=min_finite(x[k] for x in parts)
    chosen=min((x for x in parts if math.isfinite(x["nearest_cluster_nominal_time_ns"])),key=lambda x:x["nearest_cluster_nominal_time_ns"],default=None)
    r["nearest_cluster_nominal_elapsed_ns"]=chosen["nearest_cluster_nominal_elapsed_ns"] if chosen else MISSING
    r.update(combine_arrivals(parts)); r["gain_per_primary"]=r["n_collected"]/r["n_primary"] if r["n_primary"] else MISSING
    r["charge_magnitude_fC"]=r["n_collected"]*1.602176487e-4
    r["max_single_seed_collected"]=max(x["max_single_seed_collected"] for x in parts)
    r["nearest_cluster_distance_cm"]=min_finite(x.get("nearest_cluster_distance_cm",MISSING) for x in parts)
    elapsed=[x.get("seed_elapsed_s",MISSING) for x in parts]
    r["seed_elapsed_s"]=math.fsum(elapsed) if all(math.isfinite(v) for v in elapsed) else MISSING
    return r


def pair_timing(a,b,field):
    """Statistics only on the same event IDs where both selected sides respond."""
    cohort=[(x["event"],float(x[field]),float(y[field])) for x,y in zip(a,b)
            if x["event"]==y["event"] and x["n_collected"]>0 and y["n_collected"]>0
            and math.isfinite(float(x[field])) and math.isfinite(float(y[field]))]
    if len(a)!=len(b) or any(x["event"]!=y["event"] for x,y in zip(a,b)):
        raise ValueError("Unpaired A/B event IDs")
    ta=[x[1] for x in cohort];tb=[x[2] for x in cohort]
    avg=[(x+y)/2 for x,y in zip(ta,tb)]
    cov=covariances({"A":ta,"B":tb})
    expected=None
    if len(cohort)>1:
        mat=cov["sample_covariance"]
        expected=(mat[0][0]+mat[1][1]+2*mat[0][1])/4
        if not math.isclose(expected,stats(avg)["sample_std"]**2,rel_tol=1e-9,abs_tol=1e-12):
            raise ValueError("Paired timing covariance closure failed")
    return {"event_ids":[x[0] for x in cohort],"A":stats(ta),"B":stats(tb),
            "t_min_ns":stats(min(x,y) for x,y in zip(ta,tb)),"t_avg_ns":stats(avg),
            "covariance":cov,"avg_variance_from_covariance_ns2":expected,
            "correlation":(cov["sample_covariance"][0][1]/(stats(ta)["sample_std"]*stats(tb)["sample_std"])
                           if len(cohort)>1 and stats(ta)["sample_std"] and stats(tb)["sample_std"] else None)}


def time_statistics(events):
    common=[r for r in events if all(math.isfinite(r[k]) for k in TIMES)]
    # Ordered algebraic differences of event minima, which can belong to
    # different electrons. Signed times are retained and covariance included.
    chain=("nearest_cluster_nominal_time_ns","first_pre_ns","first_post_ns","first_amp_ns","first_anode_ns")
    chain_events=[r for r in events if all(math.isfinite(r[k]) for k in chain)]
    columns={"nominal":[],"pre_minus_nominal":[],"post_minus_pre":[],"amp_minus_post":[],"anode_minus_amp":[]}
    for r in chain_events:
        v=[r[k] for k in chain]; values=[v[0],*(b-a for a,b in zip(v,v[1:]))]
        for col,value in zip(columns.values(),values):col.append(value)
    cov=covariances(columns);total=None;target=None
    if cov["n"]>1:
        total=math.fsum(v for row in cov["sample_covariance"] for v in row)
        target=stats(r["first_anode_ns"] for r in chain_events)["sample_std"]**2
        if not math.isclose(total,target,rel_tol=1e-9,abs_tol=1e-9):raise ValueError("Signed-stage covariance closure failed")
    return {"native":{k:stats(r[k] for r in events) for k in TIMES},"common":{k:stats(r[k] for r in common) for k in TIMES},"common_event_ids":[r["event"] for r in common],"covariance":cov,"chain_event_ids":[r["event"] for r in chain_events],"sum_covariance_ns2":total,"sample_anode_variance_ns2":target,"definition":"Signed algebraic differences of independent event minima; same complete cohort, not causal single-electron durations."}


def scope_summary(events):
    total=lambda k:sum(r[k] for r in events)
    return {"events":len(events),"response_efficiency":wilson(sum(r["n_collected"]>0 for r in events),len(events)),
            "zero_primary_probability":wilson(sum(r["n_primary"]==0 for r in events),len(events)),
            "initial_drift_survival":wilson(total("n_primary_pre"),total("n_pre_eligible")),"initial_transmission":wilson(total("n_primary_post"),total("n_post_eligible")),
            "totals":{k:total(k) for k in COUNTS},"effective_gain_per_primary_total":total("n_collected")/total("n_primary") if total("n_primary") else None,
            "charge_fC":stats(r["charge_magnitude_fC"] for r in events),"event_gain":stats(r["gain_per_primary"] for r in events),"max_single_seed_collected":max(r["max_single_seed_collected"] for r in events),"timing":time_statistics(events)}


def analyze(run):
    meta=read_json(run/"run_parameters.json");cfg=read_json(run/"response_settings.json");primary=resolve_existing(meta["primary_run"]);pc=read_json(primary/"primary_settings.json")
    if any(sha(primary/p)!=h for p,h in meta["primary_input_sha256"].items()):raise ValueError("Primary source changed")
    index=range(meta["start_event"],meta["start_event"]+meta["events"]);source_sides=pc["sides"]
    source={(int(r["event"]),r["side"]):r for r in rows(primary/"csv/primary_events.csv") if int(r["event"]) in index}
    if len(source)!=len(index)*len(source_sides):raise ValueError("Missing source event, including zero events")
    nearest={}
    for c in rows(primary/"csv/primary_clusters.csv"):
        key=(int(c["event"]),c["side"])
        if key not in source:continue
        d,t=float(c["mesh_distance_cm"]),float(c["t_ns"])
        if key not in nearest or d<nearest[key][0]:nearest[key]=(d,t)
    children=defaultdict(list); electron_keys={}; expected={}
    for e in rows(primary/"csv/primary_electrons.csv"):
        key=(int(e["event"]),e["side"],int(e["cluster"]),int(e["electron"]))
        if key[:2] in source:expected[key]=e
    for r in rows(run/"csv/electron_transport.csv"):
        key=(int(r["event"]),r["side"],int(r["cluster"]),int(r["electron"]))
        if key not in expected or key in electron_keys:raise ValueError("Response seed identity mismatch")
        e=expected[key]
        if any(float(r[k])!=float(e[k]) for k in ("x_cm","y_cm","z_cm")) or float(r["creation_t_ns"])!=float(e["t_ns"]):raise ValueError("Response coordinates/time differ from HEED")
        if key[1] not in meta["active_sides"] and (int(r["transported"]) or int(r["n_collected"])):raise ValueError("Inactive side transported")
        if int(r["post_yield"])!=int(r["primary_post"])+int(r["descendants_post"]):raise ValueError("Lineage accounting")
        electron_keys[key]=r;children[key[:2]].append(r)
    if set(electron_keys)!=set(expected):raise ValueError("Missing initial electron response rows")
    arrival_file=run/"csv/collected_arrivals.csv"
    if cfg["raw_arrivals"]:
        arrivals=defaultdict(list)
        for r in rows(arrival_file):
            key=(int(r["event"]),r["side"],int(r["cluster"]),int(r["electron"]))
            if key not in electron_keys:raise ValueError("Unexpected collected endpoint")
            arrivals[key].append(float(r["t_ns"]))
        for key,e in electron_keys.items():
            ts=arrivals[key];n=int(e["n_collected"])
            if len(ts)!=n:raise ValueError("Raw arrival count mismatch")
            if n:
                s=stats(ts)
                for k,v in (("first_anode_ns",min(ts)),("last_anode_ns",max(ts)),("mean_anode_ns",s["mean"]),("arrival_rms_ns",s["rms"])):
                    if not math.isclose(float(e[k]),v,abs_tol=1e-9,rel_tol=1e-9):raise ValueError("Raw arrival time moments mismatch")
    terminal_file=run/"csv/electron_endpoints.csv"
    if cfg.get("raw_endpoints",False):
        totals=Counter();hits=Counter()
        pcb_cm=meta["field_settings"]["geometry"]["pcb_h_mm"]*.1
        tolerance=meta["configuration"]["defaults"]["COLLECTION_TOLERANCE_UM"]*1e-4
        for r in rows(terminal_file):
            key=(int(r["event"]),r["side"],int(r["cluster"]),int(r["electron"]))
            if key not in electron_keys or int(r["endpoint"])!=totals[key]:
                raise ValueError("Terminal endpoint identity/order mismatch")
            endz=float(r["z_cm"])
            expected_hit=int(r["status"])==-5 and abs(endz-(1 if key[1]=="A" else -1)*pcb_cm/2)<tolerance
            if int(r["collected"])!=int(expected_hit):raise ValueError("Terminal collection mismatch")
            if int(r["endpoint"])==0:
                e=electron_keys[key]
                if int(e["primary_status"])!=int(r["status"]) or any(float(e["primary_end_"+v])!=float(r[v]) for v in ("x_cm","y_cm","z_cm","t_ns")):
                    raise ValueError("Primary termination mismatch")
            totals[key]+=1;hits[key]+=int(expected_hit)
        for key,e in electron_keys.items():
            if totals[key]!=int(e["n_endpoints"]) or hits[key]!=int(e["n_collected"]):
                raise ValueError("Terminal/count mismatch")
    events=[];joint=[];scopes=defaultdict(list)
    for i in index:
        parts=[]
        for side in source_sides:
            r=aggregate_event(i,side,side in meta["active_sides"],source[i,side],children[i,side],nearest.get((i,side)),meta["drift_velocities_cm_per_ns"].get(side))
            events.append(r);scopes[side].append(r)
            if r["active"]:parts.append(r)
        j=combine_event(i,parts);joint.append(j);scopes["joint"].append(j)
    paired=run/"csv/muon_paired.csv"; event_file=run/"csv/muon_events.csv"
    with event_file.open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(events[0]));w.writeheader();w.writerows(events)
    with paired.open("w",newline="") as f:
        joint_fields=[k for k in joint[0] if k not in ("event","side","active")]
        side_fields=["n_primary","n_collected","first_anode_ns","charge_centroid_ns"]
        w=csv.writer(f);w.writerow(["event",*(f"{s}_{k}" for s in source_sides for k in side_fields),*(f"joint_{k}" for k in joint_fields)])
        for j,i in zip(joint,range(len(joint))):w.writerow([j["event"],*(scopes[s][i][k] for s in source_sides for k in side_fields),*(j[k] for k in joint_fields)])
    timing={s:scope_summary(v) for s,v in scopes.items()}
    if source_sides=="AB":
        common=[i for i,(a,b) in enumerate(zip(scopes["A"],scopes["B"])) if a["n_collected"] and b["n_collected"]]
        timing["both_collected_common"]={"event_ids":[joint[i]["event"] for i in common],"scopes":{s:{k:stats(scopes[s][i][k] for i in common) for k in ("first_anode_ns","charge_centroid_ns")} for s in scopes}}
        timing["paired_min_avg"]={k:pair_timing(scopes["A"],scopes["B"],k) for k in ("first_anode_ns","charge_centroid_ns")}
        pair_file=run/"csv/particle_pair_timing.csv"
        with pair_file.open("w",newline="") as f:
            w=csv.writer(f);w.writerow(["event","both_collected","first_min_ns","first_avg_ns","centroid_min_ns","centroid_avg_ns"])
            for a,b in zip(scopes["A"],scopes["B"]):
                valid=a["n_collected"]>0 and b["n_collected"]>0
                times=[]
                for k in ("first_anode_ns","charge_centroid_ns"):
                    times.extend([min(a[k],b[k]),(a[k]+b[k])/2] if valid else [MISSING,MISSING])
                w.writerow([a["event"],int(valid),*times])
    report={"settings":cfg,"incident_particle":meta.get("incident_particle",{"particle":pc.get("particle","mu-")}),"physical_active_sides":meta["active_sides"],"scopes":timing,"loss_counts":dict(Counter(r["primary_loss_type"] for r in electron_keys.values())),"approximation":meta["approximation"],"raw_endpoint_time_verification":cfg["raw_arrivals"],"raw_terminal_verification":cfg.get("raw_endpoints",False)}
    ints={"event","active",*COUNTS,"max_single_seed_collected"}; transport_ints={"event","cluster","electron","seed","transported","primary_status","ne","ni","n_endpoints","n_collected","pre_eligible","post_eligible","primary_pre","primary_post","descendants_post","any_post","post_yield","n_ion_drift","n_ion_mesh","n_ion_amp","n_ion_outside"}
    pair_ints={"event",*(f"{s}_{k}" for s in source_sides for k in ("n_primary","n_collected")),*(f"joint_{k}" for k in (*COUNTS,"max_single_seed_collected"))}
    tables=[("ElectronTransport",run/"csv/electron_transport.csv",transport_ints,{"side","primary_loss_type"}),("MuonEvents",event_file,ints,{"side"}),("MuonPaired",paired,pair_ints,set())]
    if cfg["raw_arrivals"]:tables.append(("CollectedArrivals",arrival_file,{"event","cluster","electron","endpoint"},{"side"}))
    if cfg.get("raw_endpoints",False):tables.append(("ElectronEndpoints",terminal_file,{"event","cluster","electron","endpoint","status","collected"},{"side"}))
    if source_sides=="AB":tables.append(("ParticlePairTiming",pair_file,{"event","both_collected"},set()))
    # Primary source raw ROOT tables remain immutable and are content-hash linked.
    report["root_checks"]=save_root(run/"root/muon_response.root",tables,{"Metadata":meta,"TimingSummary":timing,"AvalancheSummary":report})
    plot_distributions(run/"muon_timing.png",[(k,"ns",{s:[r[k] for r in scopes[s]] for s in source_sides}) for k in ("nearest_cluster_nominal_time_ns","first_pre_ns","first_post_ns","first_ionisation_ns","first_amp_ns","first_anode_ns","charge_centroid_ns","arrival_rms_ns")],f"{pc.get('particle','mu-')} intrinsic time observables")
    write_json(run/"muon_summary.json",report);print("Verified muon response rows, moments, common cohorts and ROOT")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);s=p.add_subparsers(dest="mode",required=True)
    a=s.add_parser("prepare");a.add_argument("run",type=resolve_existing);a.add_argument("primary",type=resolve_existing);a.add_argument("gas_run",type=resolve_existing);a.add_argument("basis",type=Path);a.add_argument("start",type=int);a.add_argument("count",type=int);a.add_argument("sides");a.add_argument("seed",type=int)
    b=s.add_parser("analyze");b.add_argument("run",type=resolve_existing)
    args=p.parse_args()
    if args.mode=="prepare":prepare(args.run,args.primary,args.gas_run,args.basis,args.start,args.count,args.sides,args.seed)
    else:analyze(args.run)

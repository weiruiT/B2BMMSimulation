"""Small deterministic checks of paired statistics and frozen campaign bookkeeping."""
import json
import math
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

PROJECT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(PROJECT/"analysis"), str(PROJECT/"scripts")]
from phase2_muon import pair_timing
from phase02_particle_campaign import suppress_tiny_sample_rms_error
from run_particle_batches import make_plan, valid_run, run_tasks, select_pending, manifest_lock, diagnose_attempt, live_attempts
from campaign_status import ranges
from campaign_statistics import common_selection, detailed_stats, scope_stats
import os
import subprocess


class Phase02ProgressTests(unittest.TestCase):
    def test_resume_timeout_and_bounded_event_range(self):
        with tempfile.TemporaryDirectory() as td:
            path=Path(td)/"campaign.json"
            tasks=[dict(start_event=i,events=1,case=s,attempts=[],accepted_run=None) for i in (1,2) for s in ("A","B","AB")]
            plan=dict(campaign="test",primary=td,gas=td,seed=11,HV_V=760,Ed_Vcm=3500,timeout_s=7200,
                      raw_terminals=True,raw_arrivals=True,tasks=tasks,start_event=1,events=2)
            with patch("run_particle_batches.resolve_existing",side_effect=Path), \
                 patch("run_particle_batches.inputs",return_value={}), \
                 patch("run_particle_batches.source_counts",return_value={}), \
                 patch("run_particle_batches.validate_controller_environment"), \
                 patch("run_particle_batches.observed_timeout",return_value=28800), \
                 patch("run_particle_batches.live_attempts",return_value={}), \
                 patch("run_particle_batches.reference_provenance",return_value={"fixture":True}), \
                 patch("run_particle_batches.run_id_exists",return_value=False), \
                 patch("run_particle_batches.valid_run",return_value=True), \
                 patch("run_particle_batches.subprocess.Popen") as launch:
                launch.return_value.pid=123
                launch.return_value.wait.return_value=0
                self.assertTrue(run_tasks(path,plan,1,0,attempt_timeout=28800,through_event=1,exact=[(1,"A")]))
            saved=json.loads(path.read_text())
            self.assertEqual(saved["timeout_s"],7200)
            self.assertEqual(saved["tasks"][0]["attempts"][0]["timeout_s"],28800)
            self.assertEqual(saved["tasks"][0]["attempts"][0]["observed_timeout_s"],28800)
            self.assertTrue(saved["tasks"][0]["attempts"][0]["timeout_confirmed"])
            self.assertGreaterEqual(saved["tasks"][0]["attempts"][0]["wall_s"],0)
            self.assertTrue(saved["tasks"][0]["accepted_run"])
            self.assertEqual(saved["tasks"][1]["attempts"],[])
            launch.assert_called_once()
            self.assertEqual(launch.call_args.kwargs["env"]["B2B_TIMEOUT"],"28800")
            self.assertEqual(select_pending(saved,1,[(1,"A")]),[])
            self.assertEqual(launch.call_args.kwargs["env"]["B2B_ACTIVE_SIDES"],"A")

    def test_failed_retry_exact_selection_and_lock(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td)/"campaign.json"
            tasks=[dict(start_event=1,events=1,case=s,attempts=[],accepted_run=None) for s in ("A","B","AB")]
            tasks[1]["attempts"]=[{"run_id":"test_B_e1_n1_a1","status":"failed","exit_code":124,"wall_s":7201,"timeout_s":7200}]
            plan=dict(campaign="test",primary=td,gas=td,seed=11,HV_V=760,Ed_Vcm=3500,timeout_s=7200,
                      raw_terminals=True,raw_arrivals=True,tasks=tasks,start_event=1,events=1)
            with manifest_lock(p):
                with self.assertRaises(RuntimeError):
                    with manifest_lock(p):pass
            with patch("run_particle_batches.resolve_existing",side_effect=Path), \
                 patch("run_particle_batches.inputs",return_value={}), \
                 patch("run_particle_batches.source_counts",return_value={}), \
                 patch("run_particle_batches.validate_controller_environment"), \
                 patch("run_particle_batches.observed_timeout",return_value=28800), \
                 patch("run_particle_batches.live_attempts",return_value={}), \
                 patch("run_particle_batches.reference_provenance",return_value={"fixture":True}), \
                 patch("run_particle_batches.run_id_exists",return_value=False), \
                 patch("run_particle_batches.valid_run",return_value=True), \
                 patch("run_particle_batches.subprocess.Popen") as launch:
                launch.return_value.pid=124
                launch.return_value.wait.return_value=0
                self.assertTrue(run_tasks(p,plan,1,0,28800,1,[(1,"B")]))
            saved=json.loads(p.read_text())
            self.assertEqual(len(saved["tasks"][1]["attempts"]),2)
            first,second=saved["tasks"][1]["attempts"]
            self.assertEqual(first["exit_code"],124);self.assertEqual(first["timeout_s"],7200)
            self.assertEqual(second["run_id"],"test_B_e1_n1_a2")
            self.assertEqual(second["timeout_s"],28800)
            self.assertEqual(second["status"],"completed")
            self.assertEqual(second["exit_code"],0)
            self.assertEqual(len(saved["tasks"][0]["attempts"]),0)
            self.assertEqual(len(saved["tasks"][2]["attempts"]),0)
            self.assertEqual(select_pending(saved,1,[(1,"B")]),[])
            self.assertRaises(ValueError,select_pending,saved,1,[(2,"AB")])

    def test_shell_timeout_and_failure_diagnostics(self):
        # Execute only configuration parsing, no field load or native simulation.
        env=dict(os.environ,B2B_TIMEOUT="28800")
        p=subprocess.run(["bash","-c",'source scripts/run_common.sh; printf "%s" "$transport_timeout"'],cwd=PROJECT,env=env,text=True,capture_output=True)
        self.assertEqual(p.returncode,0);self.assertEqual(p.stdout,"28800")
        # GNU timeout semantics on a trivial process, not an avalanche.
        p=subprocess.run(["bash","-c",'source scripts/run_common.sh; timeout "${transport_timeout}s" sleep 2'],cwd=PROJECT,env=dict(env,B2B_TIMEOUT="1"),capture_output=True)
        self.assertEqual(p.returncode,124)
        with tempfile.TemporaryDirectory() as td:
            run=Path(td)
            for stage,code,expected in (("environment",2,"environment_initialization"),("transport",124,"transport_timeout")):
                (run/"run_status.json").write_text(json.dumps({"status":"failed","stage":stage,"exit_code":code}))
                got=diagnose_attempt({"status":"failed","exit_code":code},run)
                self.assertEqual(got["failure_reason"],expected)

    def test_live_worker_identity(self):
        # A tiny non-simulation subprocess verifies inherited run-ID detection.
        with subprocess.Popen(["sleep","5"],env=dict(os.environ,B2B_RUN_ID="fixture_live")) as proc:
            try:self.assertIn(proc.pid,live_attempts(["fixture_live"]).get("fixture_live",[]))
            finally:proc.terminate();proc.wait()

    def test_timeout_continues_environment_failure_stops_queue(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);path=root/"campaign.json"
            tasks=[dict(start_event=1,events=1,case=s,attempts=[],accepted_run=None) for s in ("A","B","AB")]
            plan=dict(campaign="test",primary=td,gas=td,seed=11,HV_V=760,Ed_Vcm=3500,timeout_s=7200,
                      raw_terminals=True,raw_arrivals=True,tasks=tasks,start_event=1,events=1)
            for rid,stage,code in (("test_A_e1_n1_a1","transport",124),("test_B_e1_n1_a1","environment",2)):
                r=root/rid;r.mkdir()
                (r/"run_status.json").write_text(json.dumps({"status":"failed","stage":stage,"exit_code":code}))
            with patch("run_particle_batches.resolve_existing",side_effect=Path), \
                 patch("run_particle_batches.inputs",return_value={}), \
                 patch("run_particle_batches.source_counts",return_value={}), \
                 patch("run_particle_batches.validate_controller_environment"), \
                 patch("run_particle_batches.live_attempts",return_value={}), \
                 patch("run_particle_batches.run_id_exists",return_value=False), \
                 patch("run_particle_batches.run_path",side_effect=lambda rid:root/rid), \
                 patch("run_particle_batches.subprocess.Popen") as launch:
                launch.return_value.pid=99;launch.return_value.wait.side_effect=[124,2]
                self.assertFalse(run_tasks(path,plan,1,0,28800,1))
            saved=json.loads(path.read_text());self.assertEqual(launch.call_count,2)
            self.assertEqual(saved["tasks"][0]["attempts"][0]["failure_reason"],"transport_timeout")
            self.assertEqual(saved["tasks"][1]["attempts"][0]["failure_reason"],"environment_initialization")
            self.assertEqual(saved["tasks"][2]["attempts"],[])

    def test_common_selection_and_event_bootstrap(self):
        c,m=common_selection({"A":{0:0,1:0,2:0},"B":{0:0,2:0},"AB":{0:0,2:0}},0,2)
        self.assertEqual(c,[0,2]);self.assertEqual(m,[1])
        with self.assertRaises(ValueError):common_selection({"A":{0:0},"B":{0:0}},0,1,True)
        self.assertEqual(ranges([0,1,3,4,6]),[[0,1],[3,4],[6,6]])
        r=detailed_stats([0,1,2,100,math.nan],reps=100,seed=123)
        self.assertEqual(r["n"],4);self.assertEqual(r["max"],100);self.assertEqual(r["median"],1.5)
        self.assertEqual(r,detailed_stats([0,1,2,100,math.nan],reps=100,seed=123))
        events=[{"n_primary":0,"n_collected":0,"charge_magnitude_fC":0,"first_anode_ns":math.nan},
                {"n_primary":3,"n_collected":10,"charge_magnitude_fC":.0016,"first_anode_ns":1.}]
        s=scope_stats(events,("first_anode_ns",),0,123)
        self.assertEqual(s["collection"]["denominator"],2)
        self.assertEqual(s["collection"]["numerator"],1)
        self.assertEqual(s["charge_fC"]["n"],2)
        self.assertEqual(s["native_timing"]["first_anode_ns"]["n"],1)

    def test_paired_covariance_and_missing(self):
        def event(i, n, t): return dict(event=i, n_collected=n, t=t)
        a = [event(0,1,1.), event(1,1,3.), event(2,0,math.nan)]
        b = [event(0,1,4.), event(1,1,2.), event(2,1,5.)]
        s = pair_timing(a,b,"t")
        self.assertEqual(s["event_ids"], [0,1])
        self.assertEqual(s["t_avg_ns"]["mean"], 2.5)
        self.assertEqual(s["avg_variance_from_covariance_ns2"], 0.)
        self.assertAlmostEqual(s["correlation"], -1.)
        self.assertEqual(s["t_min_ns"]["mean"], 1.5)
        suppress_tiny_sample_rms_error(s)
        self.assertIsNone(s["t_min_ns"]["rms_se_delta_method"])
        with self.assertRaises(ValueError): pair_timing(a,b[::-1],"t")

    def test_campaign_frozen_ranges_and_acceptance(self):
        def write(p, data):
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_text(json.dumps(data))
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);primary=root/"p";gas=root/"gas"
            for p in (primary,gas): write(p/"run_status.json",{"status":"completed"})
            write(primary/"primary_settings.json",{"sides":"AB","events":10,"particle":"pi-","momentum_eV_c":350e6})
            for p in [primary/"csv"/k for k in ("primary_events.csv","primary_clusters.csv","primary_electrons.csv")]+[gas/"csv/gas_transport.csv"]:
                p.parent.mkdir(exist_ok=True);p.write_text("synthetic bookkeeping input")
            plan=make_plan(primary,gas,"test",1,5,2,11,760,3500,120,True)
            for side in ("A","B","AB"):
                got=[i for t in plan["tasks"] if t["case"]==side for i in range(t["start_event"],t["start_event"]+t["events"])]
                self.assertEqual(got,list(range(1,6)))
            with self.assertRaises(ValueError): make_plan(primary,gas,"invalid",7,5,2,11,760,3500,120,True)
            task=plan["tasks"][0];run=root/"response"
            write(run/"run_status.json",{"status":"completed"})
            m=dict(start_event=1,events=2,active_sides="A",seed=11,primary_input_sha256=plan["primary_input_sha256"],gas_table_sha256=plan["gas_table_sha256"],field_settings={"geometry":{"drift_a_mm":3,"drift_b_mm":3},"side_a":{"hv_V":760,"edrift_V_cm":3500,"v_anode_V":0,"v_mesh_V":-760,"v_cathode_V":-1810},"side_b":{"hv_V":0,"edrift_V_cm":0,"v_anode_V":0,"v_mesh_V":0,"v_cathode_V":0}})
            write(run/"run_parameters.json",m)
            cfg={k:m[k] for k in ("start_event","events","active_sides","seed")}
            cfg.update(source_electrons=0,transported_electrons=0,raw_arrivals=True,raw_endpoints=True)
            write(run/"response_settings.json",cfg)
            counts=dict.fromkeys(("n_primary","n_transported","ne","n_endpoints","n_collected"),0)
            write(run/"muon_summary.json",{"root_checks":{"MuonEvents":{"entries":4},"MuonPaired":{"entries":2},"ElectronTransport":{"entries":0},"ParticlePairTiming":{"entries":2},"CollectedArrivals":{"entries":0},"ElectronEndpoints":{"entries":0}},"raw_endpoint_time_verification":True,"raw_terminal_verification":True,"scopes":{"A":{"totals":counts},"B":{"totals":counts}}})
            f=run/"root/muon_response.root";f.parent.mkdir();f.touch()
            f=run/"csv/muon_events.csv";f.parent.mkdir()
            f.write_text("event,side,active,n_primary,n_transported,ne,n_endpoints,n_collected\n1,A,1,0,0,0,0,0\n1,B,0,0,0,0,0,0\n2,A,1,0,0,0,0,0\n2,B,0,0,0,0,0,0\n")
            (run/"csv/electron_transport.csv").write_text("event,side,cluster,electron,transported,ne,n_endpoints,n_collected\n")
            (run/"csv/muon_paired.csv").write_text("event,joint_n_primary,joint_n_collected\n1,0,0\n2,0,0\n")
            self.assertTrue(valid_run(run,task,plan,root_check=False))
            f.write_text("event,side,active,n_primary,n_transported,ne,n_endpoints,n_collected\n1,A,1,0,0,0,0,0\n1,B,0,0,0,0,0,0\n2,A,1,0,0,0,0,0\n2,A,1,0,0,0,0,0\n")
            self.assertFalse(valid_run(run,task,plan,root_check=False))
            m["field_settings"]["side_b"]["hv_V"]=760;write(run/"run_parameters.json",m)
            self.assertFalse(valid_run(run,task,plan,root_check=False))


if __name__=="__main__": unittest.main()

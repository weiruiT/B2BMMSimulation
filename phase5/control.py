"""One explicit control injection, only against the B legacy smoke record."""
import sys
from plan import tasks, accepted, attempt
from common import Path, sha, require, verify, engine, write_json, read_json


def control(e,smoke,out):
    task=list(tasks(1,True))[2]
    target=accepted(smoke/task["task"])
    require(target and verify()==read_json(smoke/"plan.json")["inputs"],"missing reference")
    attempt(engine(e,"single_electron"),out,task,300,control=True)
    checks={}
    for name in ["csv/validation_B.csv","csv/validation_B.csv.endpoints.csv",
                 "csv/validation_B.csv.rng","signal_B/csv/raw_signal.csv","signal_B/csv/signal_checks.csv"]:
        checks[name]=sha(target/name)
        require(sha(out/name)==checks[name],name)
    write_json(out/"identical.json",checks)


if __name__=="__main__":
    require(len(sys.argv)==5 and sys.argv[4]=="--execute-one","ENGINE SMOKE FRESH --execute-one")
    out=Path(sys.argv[3])
    out.mkdir()
    control(Path(sys.argv[1]),Path(sys.argv[2]),out)

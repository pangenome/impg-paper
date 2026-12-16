import json,sys,subprocess
from datetime import datetime as D
f=lambda s:D.fromisoformat(s.replace("Z","+00:00"))
for rid in sys.argv[1:]:
  jobs=json.loads(subprocess.check_output(["gh","api","repos/pangenome/impg/actions/runs/%s/jobs"%rid]))["jobs"]
  for j in jobs:
    print("== run",rid,j["name"],j["id"],"created",j["created_at"],"started",j["started_at"],"done",j["completed_at"])
    for s in j["steps"]:
      if s.get("started_at") and s.get("completed_at"):
        print("   %6.1fs %s"%((f(s["completed_at"])-f(s["started_at"])).total_seconds(),s["name"]))

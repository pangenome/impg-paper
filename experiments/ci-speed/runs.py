import json,sys,subprocess
from datetime import datetime as D
f=lambda s:D.fromisoformat(s.replace("Z","+00:00"))
n=sys.argv[1] if len(sys.argv)>1 else "20"
extra=sys.argv[2:]
runs=json.loads(subprocess.check_output(["gh","run","list","--repo","pangenome/impg","--workflow","CI","--limit",n,"--json","databaseId,event,headBranch,conclusion,createdAt,status"]+extra))
for r in runs:
  j=json.loads(subprocess.check_output(["gh","run","view",str(r["databaseId"]),"--repo","pangenome/impg","--json","jobs"]))["jobs"]
  out=[];mx=0;tot=0;first=None;last=None
  for x in j:
    if x["startedAt"] and x["completedAt"] and x["completedAt"]>x["startedAt"]:
      m=(f(x["completedAt"])-f(x["startedAt"])).total_seconds()/60
      mx=max(mx,m);tot+=m
      out.append("%s=%.1f(%s)"%(x["name"].replace("test (","").rstrip(")"),m,x["conclusion"]))
      last=max(last or f(x["completedAt"]),f(x["completedAt"]))
  e2e=(last-f(r["createdAt"])).total_seconds()/60 if last else 0
  print(r["databaseId"],r["event"],r["headBranch"][:22],r["conclusion"],r["createdAt"],"max=%.1f sum=%.1f created->done=%.1f"%(mx,tot,e2e)," ".join(out))

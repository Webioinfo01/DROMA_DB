#!/usr/bin/env python3
"""Download TCGA COAD/READ/BLCA/LIHC expression (STAR counts) + survival TSV from GDC API.
Parallel, resume-capable (re-run to continue)."""
import json, os, time, urllib.request, urllib.parse
from concurrent.futures import ThreadPoolExecutor, as_completed

API = "https://api.gdc.cancer.gov"
BASE = "/Users/peng/Desktop/Project/phd/droma_1014/Input/raw/TCGA_raw"
PROJECTS = [
    "TCGA-COAD", "TCGA-READ", "TCGA-BLCA", "TCGA-LIHC",          # 原有 4 个
    "TCGA-BRCA", "TCGA-STAD", "TCGA-PAAD",                       # 2026-10-14 追加
    "TCGA-LUAD", "TCGA-LUSC", "TCGA-SKCM",                       # 2026-10-14 追加
]
WORKERS = 16
os.makedirs(BASE, exist_ok=True)

def post_json(path, payload, retries=5):
    for i in range(retries):
        try:
            req = urllib.request.Request(API + path, data=json.dumps(payload).encode(),
                                         headers={"Content-Type": "application/json"})
            with urllib.request.urlopen(req, timeout=300) as r:
                return json.loads(r.read())
        except Exception:
            if i == retries - 1: raise
            time.sleep(10 * (i + 1))

def fetch(path, retries=5):
    for i in range(retries):
        try:
            with urllib.request.urlopen(API + path, timeout=600) as r:
                return r.read()
        except Exception:
            if i == retries - 1: raise
            time.sleep(10 * (i + 1))

def list_files(project):
    filters = {"op": "and", "content": [
        {"op": "=", "content": {"field": "cases.project.project_id", "value": project}},
        {"op": "=", "content": {"field": "files.data_type", "value": "Gene Expression Quantification"}},
        {"op": "=", "content": {"field": "files.data_format", "value": "TSV"}},
        {"op": "=", "content": {"field": "files.analysis.workflow_type", "value": "STAR - Counts"}},
        {"op": "=", "content": {"field": "files.access", "value": "open"}},
    ]}
    hits, offset = [], 0
    while True:
        res = post_json("/files", {"filters": filters, "size": 500, "from": offset,
                                   "fields": "file_id,file_name,cases.submitter_id,file_size"})
        batch = res["data"]["hits"]
        hits.extend(batch)
        if len(hits) >= res["data"]["pagination"]["total"] or not batch:
            return hits
        offset += len(batch)

def one_file(f, outdir):
    name = f"{f['cases'][0]['submitter_id']}__{f['file_name']}"
    dest = os.path.join(outdir, name)
    if os.path.exists(dest) and os.path.getsize(dest) == f.get("file_size"):
        return
    data = fetch(f"/data/{f['file_id']}")
    with open(dest, "wb") as fh:
        fh.write(data)

def survival_tsv(project):
    out = os.path.join(BASE, f"{project}_cases_survival.tsv")
    if os.path.exists(out) and os.path.getsize(out) > 1000:
        return
    flt = urllib.parse.quote(json.dumps(
        {"op": "=", "content": {"field": "project.project_id", "value": project}}))
    fields = ("case_id,submitter_id,demographic.vital_status,diagnoses.days_to_death,"
              "diagnoses.days_to_last_follow_up,diagnoses.age_at_diagnosis,diagnoses.vital_status,"
              "diagnoses.primary_diagnosis,diagnoses.tissue_or_organ_of_origin,diagnoses.morphology,"
              "diagnoses.tumor_stage,diagnoses.ajcc_pathologic_stage,"
              "project.project_id,samples.sample_type")
    data = fetch(f"/cases?filters={flt}&fields={fields}&format=tsv&size=700")
    with open(out, "wb") as fh:
        fh.write(data)
    print(f"{project}: survival TSV saved", flush=True)

for proj in PROJECTS:
    print(f"=== {proj} ===", flush=True)
    survival_tsv(proj)
    expr = list_files(proj)
    outdir = os.path.join(BASE, proj, "expression_star_counts")
    os.makedirs(outdir, exist_ok=True)
    print(f"{proj}: {len(expr)} expression files", flush=True)
    done, fail = 0, []
    with ThreadPoolExecutor(max_workers=WORKERS) as ex:
        futs = {ex.submit(one_file, f, outdir): f for f in expr}
        for fut in as_completed(futs):
            try:
                fut.result(); done += 1
            except Exception as e:
                fail.append((futs[fut]["file_id"], str(e)[:80]))
            if done % 100 == 0:
                print(f"  {proj}: {done}/{len(expr)}", flush=True)
    if fail:
        with open(os.path.join(outdir, "failed.txt"), "w") as fh:
            fh.write("\n".join(f"{i}\t{e}" for i, e in fail) + "\n")
        print(f"  {proj}: {len(fail)} FAILED (see failed.txt)", flush=True)
    print(f"  {proj}: finished {len(expr)-len(fail)}/{len(expr)}", flush=True)
print("ALL DONE", flush=True)

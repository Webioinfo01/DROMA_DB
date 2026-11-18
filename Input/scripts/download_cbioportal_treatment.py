#!/usr/bin/env python3
"""从 cBioPortal REST API 拉取 TCGA pan_can_atlas_2018 的
   (1) 患者级临床数据（OS/DSS/DFS/PFS + 年龄/分期等）
   (2) Treatment timeline（AGENT 级用药记录）
写入 Input/raw/cbioportal_tcga/<study>_tcga_pan_can_atlas_2018/
  - clinical_patient.tsv   患者级临床，长表(patient_id, attribute, value)
  - clinical_patient_wide.tsv  宽表，一行一患者
  - treatments.tsv         用药记录宽表

S3 datahub 桶已关闭（403），改用 www.cbioportal.org/api。
原有的 coadread/blca/lihc 三个目录仍是 S3 tarball 原生格式，未改动。
"""
import csv
import json
import os
import sys
import time
import urllib.request

API = "https://www.cbioportal.org/api"
BASE = "/Users/peng/Desktop/Project/phd/droma_1014/Input/raw/cbioportal_tcga"
UA = {"User-Agent": "Mozilla/5.0"}
PAGE = 10000


def get(url, retries=5):
    for i in range(retries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA),
                                        timeout=240) as r:
                return json.loads(r.read())
        except Exception:
            if i == retries - 1:
                raise
            time.sleep(8 * (i + 1))


def page_all(path, params):
    """path 不带 query；params 为 dict"""
    qs = "&".join(f"{k}={v}" for k, v in params.items())
    out, page = [], 0
    while True:
        batch = get(f"{API}{path}?{qs}&pageSize={PAGE}&pageNumber={page}")
        if not batch:
            break
        out.extend(batch)
        if len(batch) < PAGE:
            break
        page += 1
    return out


def fetch_study(study):
    outdir = os.path.join(BASE, study)
    os.makedirs(outdir, exist_ok=True)
    print(f"=== {study} ===", flush=True)

    # 1) 患者级临床
    pat = page_all(f"/studies/{study}/clinical-data",
                   {"clinicalDataType": "PATIENT"})
    long = [(r["patientId"], r["clinicalAttributeId"], r["value"]) for r in pat]
    with open(os.path.join(outdir, "clinical_patient.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["patient_id", "attribute", "value"])
        w.writerows(long)
    attrs = sorted({a for _, a, _ in long})
    pids = sorted({p for p, _, _ in long})
    with open(os.path.join(outdir, "clinical_patient_wide.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["PATIENT_ID"] + attrs)
        byp = {p: {} for p in pids}
        for p, a, v in long:
            byp[p][a] = v
        for p in pids:
            w.writerow([p] + [byp[p].get(a, "") for a in attrs])
    print(f"  clinical: {len(pat)} records, {len(pids)} patients, "
          f"{len(attrs)} attributes", flush=True)

    # 2) Treatment timeline
    ev = page_all(f"/studies/{study}/clinical-events", {})
    tr = [e for e in ev if e["eventType"] == "Treatment"]
    rows = []
    for e in tr:
        att = {a["key"]: a["value"] for a in e.get("attributes", [])}
        rows.append({
            "PATIENT_ID": e["patientId"],
            "EVENT_TYPE": e["eventType"],
            "START_DAYS_SINCE_DIAGNOSIS": e.get("startNumberOfDaysSinceDiagnosis", ""),
            "STOP_DAYS_SINCE_DIAGNOSIS": e.get("stopNumberOfDaysSinceDiagnosis", ""),
            "AGENT": att.get("AGENT", ""),
            "TREATMENT_TYPE": att.get("TREATMENT_TYPE", ""),
            "TREATMENT_SUBTYPE": att.get("TREATMENT_SUBTYPE", ""),
            "NUMBER_OF_CYCLES": att.get("NUMBER_OF_CYCLES", ""),
            "PRESCRIBED_DOSE": att.get("PRESCRIBED_DOSE", ""),
            "PRESCRIBED_DOSE_UNITS": att.get("PRESCRIBED_DOSE_UNITS", ""),
            "REGIMEN_NUMBER": att.get("REGIMEN_NUMBER", ""),
            "REGIMEN_INDICATION": att.get("REGIMEN_INDICATION", ""),
            "MEASURE_OF_RESPONSE": att.get("MEASURE_OF_RESPONSE", ""),
            "TX_ON_CLINICAL_TRIAL": att.get("TX_ON_CLINICAL_TRIAL", ""),
            "ROUTE_OF_ADMINISTRATION": att.get("ROUTE_OF_ADMINISTRATION", ""),
            "THERAPY_ONGOING": att.get("THERAPY_ONGOING", ""),
        })
    if rows:
        cols = list(rows[0].keys())
        with open(os.path.join(outdir, "treatments.tsv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
            w.writeheader()
            w.writerows(rows)
    print(f"  treatments: {len(rows)} events, "
          f"{len({r['PATIENT_ID'] for r in rows})} patients", flush=True)
    return len(pat), len(tr)


if __name__ == "__main__":
    studies = sys.argv[1:] or [
        "brca_tcga_pan_can_atlas_2018",
        "stad_tcga_pan_can_atlas_2018",
        "paad_tcga_pan_can_atlas_2018",
        "luad_tcga_pan_can_atlas_2018",
        "lusc_tcga_pan_can_atlas_2018",
        "skcm_tcga_pan_can_atlas_2018",
    ]
    for s in studies:
        try:
            fetch_study(s)
        except Exception as e:
            print(f"  !! {s} FAILED: {e}", flush=True)
    print("DONE", flush=True)

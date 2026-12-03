#!/usr/bin/env python3
""" 07 Validation | FAERS disproportionality for candidate drugs

Purpose : openFDA API; ROR with 95% CI.
Inputs  : FAERS (openFDA)
Outputs : ROR 42.9 for vorinostat/TdP
Paper   : Results 3.7
Origin  : author's original analysis script (new_analyses/faers/run_faers.py)
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "config"))
from paths import *  # noqa: F401,F403

"""Disproportionality analysis of cardiovascular adverse events for the 11
prioritised candidates, using the openFDA drug-event endpoint (FAERS).

ROR = (a/b) / (c/d)
  a  reports with drug AND event
  b  reports with drug but no event
  c  reports with event but other drugs
  d  all other reports
95% CI uses the log-ROR standard error sqrt(1/a+1/b+1/c+1/d).
"""
import csv, json, time, math, os
import urllib.request, urllib.parse

OUT = os.path.dirname(os.path.abspath(__file__))
API = "https://api.fda.gov/drug/event.json"

DRUGS = ["SIROLIMUS", "TRETINOIN", "VORINOSTAT", "CURCUMIN", "LOVASTATIN",
         "GENISTEIN", "ESTRADIOL", "WORTMANNIN", "TROGLITAZONE",
         "DAUNORUBICIN", "SULFORAPHANE"]

EVENTS = ["CARDIAC FAILURE", "MYOCARDIAL INFARCTION", "ACUTE MYOCARDIAL INFARCTION",
          "ATRIAL FIBRILLATION", "VENTRICULAR TACHYCARDIA", "TORSADE DE POINTES",
          "CARDIAC ARREST", "CORONARY ARTERY DISEASE", "CEREBROVASCULAR ACCIDENT",
          "HYPOTENSION"]


def count(search):
    url = API + "?" + urllib.parse.urlencode({"search": search, "limit": 1})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(url, timeout=40) as r:
                return json.load(r)["meta"]["results"]["total"]
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return 0
            time.sleep(2 + attempt * 3)
        except Exception:
            time.sleep(2 + attempt * 3)
    return None


def drug_q(d):
    return f'patient.drug.openfda.generic_name:"{d}"'


def ev_q(e):
    return f'patient.reaction.reactionmeddrapt:"{e}"'


N_all = count("receivedate:[20040101 TO 20991231]")
print("total reports:", N_all, flush=True)
ev_tot = {}
for e in EVENTS:
    ev_tot[e] = count(ev_q(e))
    print(f"  event {e}: {ev_tot[e]}", flush=True)

rows = []
for d in DRUGS:
    n_d = count(drug_q(d))
    print(f"{d}: {n_d} reports", flush=True)
    if n_d is None:
        continue
    for e in EVENTS:
        n_de = count(f"{drug_q(d)} AND {ev_q(e)}")
        if n_de is None:
            continue
        a, b = n_de, n_d - n_de
        c, dd = ev_tot[e] - n_de, N_all - n_d - ev_tot[e] + n_de
        if min(a, b, c, dd) <= 0:
            ror = lo = hi = float("nan")
        else:
            ror = (a / b) / (c / dd)
            se = math.sqrt(1/a + 1/b + 1/c + 1/dd)
            lo, hi = math.exp(math.log(ror) - 1.96*se), math.exp(math.log(ror) + 1.96*se)
        rows.append([d, e, a, n_d, ev_tot[e], round(ror, 3),
                     round(lo, 3), round(hi, 3),
                     "signal" if (a >= 3 and lo == lo and lo > 1) else ""])
        time.sleep(0.25)

with open(os.path.join(OUT, "faers_cv_signals.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["drug", "event", "n_drug_event", "n_drug_total",
                "n_event_total", "ROR", "ROR_lower95", "ROR_upper95", "signal"])
    w.writerows(rows)
print("rows:", len(rows))

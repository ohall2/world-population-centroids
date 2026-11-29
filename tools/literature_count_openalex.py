import json,urllib.request,urllib.parse,time,csv,sys
B="https://api.openalex.org/works?"
NTL='("nighttime light" OR "night-time light" OR "nighttime lights")'
CG='("gravity center" OR "center of gravity" OR "centre of gravity" OR "standard deviational ellipse" OR "standard deviation ellipse" OR "mean center")'
CH='("urban expansion" OR "spatiotemporal" OR "change detection" OR "dynamics" OR "time series")'
def get(p):
    for i in range(5):
        try:
            return json.load(urllib.request.urlopen(B+urllib.parse.urlencode(p),timeout=60))
        except Exception as e: time.sleep(5)
    raise SystemExit("fail")
Q={"ntl":NTL,"ntl_change":NTL+" AND "+CH,"ntl_centre":NTL+" AND "+CG,"ntl_centre_pop":NTL+" AND "+CG+" AND population"}
for k,q in Q.items():
    d=get({"filter":"title_and_abstract.search:"+q,"per_page":1}); print(k,"title_abstract",d["meta"]["count"]); time.sleep(2)
d=get({"search":NTL+" AND "+CG,"per_page":1}); print("ntl_centre fulltext",d["meta"]["count"]); time.sleep(2)
d=get({"filter":"title_and_abstract.search:"+Q["ntl_centre"],"group_by":"publication_year"})
print("years",sorted((g["key"],g["count"]) for g in d["group_by"])); time.sleep(2)
d=get({"filter":"title_and_abstract.search:"+Q["ntl_centre"],"group_by":"authorships.countries"})
print("countries",[(g["key_display_name"],g["count"]) for g in d["group_by"][:6]]); time.sleep(2)
d=get({"filter":"title_and_abstract.search:"+Q["ntl_centre"],"per_page":200})
w=csv.writer(open("docs/literature/ntl_centre_openalex.csv","w",newline=""))
w.writerow(["openalex_id","doi","year","title","source","cited_by"])
for r in d["results"]:
    s=((r.get("primary_location") or {}).get("source") or {}).get("display_name")
    w.writerow([r["id"],r.get("doi"),r["publication_year"],r["title"],s,r["cited_by_count"]])
print("written",len(d["results"]))
t=[ (r["title"] or "").lower() for r in d["results"]]
for kw in ["carbon","population","econom","urban","land","ecolog","energy"]:
    print(kw,sum(kw in x for x in t))

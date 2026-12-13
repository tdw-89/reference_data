# Page through MobiDB's download_page API; write JSON lines to stdout.
import json, sys, time, urllib.request

BASE = ("https://mobidb.org/api/download_page?proteome=UP000005640&reviewed=true"
        "&format=json&limit=1000&projection=acc,length,gene,"
        "prediction-disorder-th_50,prediction-disorder-mobidb_lite,prediction-disorder-alphafold")

last, n = None, 0
while True:
    url = BASE + (f"&_id_gt={last}" if last else "")
    for attempt in range(5):
        try:
            with urllib.request.urlopen(url, timeout=300) as r:
                page = json.load(r)
            break
        except Exception as e:
            print(f"retry {attempt}: {e}", file=sys.stderr)
            time.sleep(10)
    else:
        sys.exit("MobiDB paging failed")
    rows = page.get("data", [])
    for d in rows:
        sys.stdout.write(json.dumps(d) + "\n")
    n += len(rows)
    last = page["metadata"].get("last_id")
    if not rows or not last:
        break
print(f"{n} records", file=sys.stderr)

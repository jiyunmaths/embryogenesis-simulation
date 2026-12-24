import csv
from collections import Counter, defaultdict
def load(path):
    with open(path, newline='', encoding='latin-1') as f:
        r = csv.DictReader(f); rows = list(r)
    for x in rows:
        x['Value'] = float(x['Value']); x['Time'] = int(float(x['Time'])); x['TimeM'] = float(x['TimeM']); x['Cell_number'] = int(float(x['Cell_number']))
    return rows

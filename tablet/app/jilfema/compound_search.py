"""Bounded, opt-in PubChem discovery shared by MS and ecotoxicology workflows."""
import random
import re
import time
from datetime import datetime, timezone

from jilfema import online


def search(query, mode='Name / CAS / PubChem CID', count=10, seed=None, ppm=5.0):
    """Return (PubChem rows, messages). No request is made until explicitly called.

    Random examples sample CID integers 1..1,000,000 with bounded retries; this
    is not a representative sample of PubChem or of environmental contaminants.
    """
    if not online.enabled():
        raise online.OnlineOff('Enable Online look-ups in Online services first.')
    count = int(count)
    if not 1 <= count <= 25:
        raise ValueError('Request between 1 and 25 compounds.')
    rows, messages = [], []
    if mode == 'Random examples':
        ids = random.Random(seed).sample(range(1, 1_000_001), count * 3)
        for cid in ids:
            hits = online._pubchem_props(f'compound/cid/{cid}')
            rows.extend(h for h in hits if h.get('SMILES'))
            if len(rows) >= count:
                break
            time.sleep(0.25)  # stay below PubChem's request-per-second guidance
        if len(rows) < count:
            messages.append(f'Found {len(rows)} of {count} requested examples within the bounded search.')
    elif mode == 'Neutral mass':
        mass, ppm = float(query), float(ppm)
        if not 0 < mass < 100000 or not 0 < ppm <= 10000:
            raise ValueError('Enter a positive neutral mass and tolerance (0–10,000 ppm).')
        rows = online.pubchem_mass(mass, ppm=ppm, max_records=count)
    elif mode == 'Formula':
        if not str(query).strip():
            raise ValueError('Enter a molecular formula.')
        rows = online.pubchem_formula(str(query).strip(), max_records=count)
    elif mode == 'Name / CAS / PubChem CID':
        queries = list(dict.fromkeys(q.strip() for q in str(query).splitlines() if q.strip()))
        if not queries or len(queries) > 25:
            raise ValueError('Enter 1–25 names, CAS numbers or CID identifiers, one per line.')
        for q in queries:
            cid = re.fullmatch(r'(?:PubChem\s*)?CID\s*[: ]\s*(\d+)', q, re.I)
            hits = online._pubchem_props(f'compound/cid/{int(cid[1])}') if cid else online.pubchem_name(q)
            if not hits:
                messages.append(f'Not found: {q}')
            rows.extend(hits)
            time.sleep(0.25)
    else:
        raise ValueError('Unknown compound search mode.')
    unique = {}
    for row in rows:
        if row.get('SMILES'):
            key = row.get('Identifier') or row.get('InChIKey') or row['SMILES']
            record = dict(row)
            record.setdefault("Identifier", "")
            record.setdefault("Source", "PubChem")
            cid = re.fullmatch(r'PubChem CID (\d+)', str(record.get('Identifier', '')))
            url = f'https://pubchem.ncbi.nlm.nih.gov/compound/{cid[1]}' if cid else ''
            accessed = datetime.now(timezone.utc).isoformat(timespec='seconds')
            record.update({'Source URL': url, 'Accessed (UTC)': accessed,
                           'Reference': f"PubChem, {record.get('Identifier', '')}. {url}. Accessed {accessed}.",
                           'Record type': 'Database compound identity; not experimental toxicity'})
            unique.setdefault(key, record)
    return list(unique.values())[:count if mode != 'Name / CAS / PubChem CID' else 25], messages


def resolved_frame(rows):
    """The exact column order expected by props.table; bypass fuzzy local matching."""
    import pandas as pd
    records = []
    for r in rows:
        record = {'Query': r.get('Identifier') or r['Name'], 'Name': r['Name'] or r.get('Identifier', ''),
                  'SMILES': r['SMILES'], 'Formula': r.get('Formula', ''), 'Matched as': r.get('Identifier') or 'PubChem'}
        for col in ('Source', 'Source URL', 'Accessed (UTC)', 'Reference', 'Category', 'CAS', 'Property evidence', 'Property sources'):
            record[col] = r.get(col, '')
        records.append(record)
    return pd.DataFrame(records, columns=['Query', 'Name', 'SMILES', 'Formula', 'Matched as',
                                         'Source', 'Source URL', 'Accessed (UTC)', 'Reference', 'Category', 'CAS', 'Property evidence', 'Property sources'])

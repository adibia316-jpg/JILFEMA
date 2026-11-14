"""Structure-linked mechanisms with explicit biological context and source attribution."""
import hashlib
import json
from datetime import datetime,timezone
from pathlib import Path
import re
import urllib.parse
import pandas as pd

FIELDS=['Compound','Target','Mechanism','Biological context','Action type','Evidence type','Source','Reference','Source URL','Confidence / notes']


def key(row):
    from rdkit import Chem
    mol=Chem.MolFromSmiles(str(row['SMILES']))
    if mol is None:raise ValueError('A valid structure is needed for mechanism matching.')
    return Chem.MolToInchiKey(mol)


def seal(record,row):
    r=dict(record)
    for field in FIELDS:r.setdefault(field,'')
    r['Compound']=str(row['Compound']);r['InChIKey']=key(row)
    r.setdefault('Accessed (UTC)',datetime.now(timezone.utc).isoformat(timespec='seconds'))
    stable={k:r[k] for k in FIELDS+['InChIKey']}
    r['Record ID']=hashlib.sha256(json.dumps(stable,sort_keys=True,ensure_ascii=False).encode()).hexdigest()[:20]
    return r


def offline(base):
    library=json.loads((Path(__file__).parent/'assets'/'mode_of_action.json').read_text(encoding='utf-8'))
    records=[]
    for _,row in base.iterrows():
        want=key(row)
        for entry in library:
            if entry['InChIKey']==want:
                r=dict(entry);r['Reference compound']=r.pop('Name')
                records.append(seal(r,row))
    return records


def current(records,base):
    identities={(str(r['Compound']),key(r)) for _,r in base.iterrows()}
    return [r for r in records if (r.get('Compound'),r.get('InChIKey')) in identities]


def merge(old,new):
    indexed={r['Record ID']:r for r in old}
    for r in new:indexed[r['Record ID']]={**indexed.get(r['Record ID'],{}),**r}
    return list(indexed.values())


def import_rows(frame,base):
    if not {'Compound','Mechanism','Biological context'}<=set(frame):raise ValueError('Supply Compound, Mechanism and Biological context columns.')
    names={str(r['Compound']).casefold():r for _,r in base.iterrows()}
    if len(names)!=len(base):raise ValueError('Use unique compound names before importing mechanism records.')
    clean=frame.dropna(subset=['Compound','Mechanism'])
    if clean.empty:raise ValueError('Enter at least one source-linked mechanism.')
    records=[]
    for _,entry in clean.iterrows():
        r={k:('' if pd.isna(v) else v) for k,v in entry.items()}
        if str(r.get('Evidence type',''))=='Not available':continue
        name=str(r['Compound']).strip().casefold()
        if name not in names:raise ValueError(f"{r['Compound']}: use a current compound name.")
        if r.get('InChIKey') and str(r['InChIKey'])!=key(names[name]):raise ValueError('The mechanism record structure differs from the current compound.')
        if not str(r.get('Mechanism') or '').strip():raise ValueError('Supply a mechanism description.')
        if not str(r.get('Biological context') or '').strip():raise ValueError('State the organism/assay context, or explicitly say that relevance is unknown.')
        if not str(r.get('Reference') or '').strip() and not str(r.get('Source URL') or '').strip():raise ValueError('Supply a source record link or study reference.')
        if r.get('Source URL') and not str(r['Source URL']).startswith('https://'):raise ValueError('Source record links must use https://; older links can be retained in Reference text.')
        record={field:str(r.get(field) or '') for field in FIELDS}
        for meta in ('Accessed (UTC)','Reviewed (UTC)','Reference compound'):
            if r.get(meta):record[meta]=str(r[meta])
        record['Source']=record['Source'] or 'User supplied'
        record['Evidence type']=record['Evidence type'] or 'User annotation (review source)'
        records.append(seal(record,names[name]))
    if not records:raise ValueError('No source-linked mechanism records were supplied.')
    return records


def online_mechanisms(row,opener=None):
    from jilfema import online
    want=key(row)
    hits=online._pubchem_props('compound/inchikey/'+urllib.parse.quote(want),opener=opener)
    match=next((r for r in hits if r.get('InChIKey')==want),None)
    if match is None:raise ValueError('No exact PubChem structure identity was verified; no mechanism attached.')
    cid=match['Identifier'].split()[-1]
    records=[];remaining=200
    for entry in online._pug_observations(cid,'Mechanism of Action',opener):
        text=' '.join(str(t) for t in entry.get('texts',[]) if str(t).strip())
        if not text:continue
        words=text.split()
        if remaining<=0:break
        shown=' '.join(words[:remaining]);remaining-=min(len(words),remaining)
        if len(words)>len(shown.split()):shown+=' [Excerpt; consult the source record for the full text.]'
        try:ref=json.loads(entry.get('Reference') or '{}')
        except ValueError:ref={}
        ref={k:v for k,v in ref.items() if k in ('SourceName','SourceID','Name','URL','LicenseURL','ExtendedReference')}
        records.append(seal({'Target':'See source mechanism text','Mechanism':shown,
             'Biological context':'Database-reported pharmacology; verify organism, target and assay relevance in the source.',
             'Action type':'Source reported; not inferred from EC50','Evidence type':'Database-reported mechanism (review)',
             'Source':'PubChem / original cited source','Source URL':f'https://pubchem.ncbi.nlm.nih.gov/compound/{cid}#section=Mechanism-of-Action',
             'Reference':json.dumps(ref,ensure_ascii=False),'Confidence / notes':'A pharmacological mechanism is not proof of an ecotoxicological mechanism or potency.'},row))
    return records


def table(base,saved):
    records=merge(offline(base),current(saved,base))
    known={r['Compound'] for r in records}
    for _,row in base.iterrows():
        if row['Compound'] not in known:
            records.append({'Compound':row['Compound'],'Target':'','Mechanism':'No referenced mechanism retained',
                            'Biological context':'Unknown / requires source review','Action type':'Unknown',
                            'Evidence type':'Not available','Source':'','Reference':'','Source URL':'','Confidence / notes':''})
    return pd.DataFrame(records).fillna('')


def linked_endpoints(endpoint,endpoint_base,base):
    """A name alone cannot link an older endpoint table to a new chemical structure."""
    if not isinstance(endpoint,pd.DataFrame) or endpoint.empty or not isinstance(endpoint_base,pd.DataFrame):return pd.DataFrame()
    original={str(r['Compound']):key(r) for _,r in endpoint_base.iterrows()}
    allowed=[str(r['Compound']) for _,r in base.iterrows() if original.get(str(r['Compound']))==key(r)]
    return endpoint[endpoint.Compound.isin(allowed)].copy()

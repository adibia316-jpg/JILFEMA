# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""Editable bibliography drafts from retained provenance; never invent missing citation metadata."""
import hashlib
import importlib.metadata as metadata
import json
import re
import pandas as pd

FIELDS=['Include','Author','Year','Title','Provider','Version','DOI','URL','Accessed','Type','Context','Original reference','Licence / attribution']


def text(value):
    if value is None:return ''
    if isinstance(value,(list,dict)):return json.dumps(value,ensure_ascii=False,sort_keys=True)
    return '' if pd.isna(value) else str(value).strip()


def record(**fields):
    row={k:text(fields.get(k,'')) for k in FIELDS if k!='Include'}
    row['Include']=bool(fields.get('Include',True))
    row['ID']=hashlib.sha256(json.dumps([row[k] for k in ['Author','Year','Title','URL','DOI','Version','Type','Original reference']],ensure_ascii=False).encode()).hexdigest()[:24]
    return row


def source(row,kind='Data / model source'):
    def first(*keys):return next((text(row.get(k)) for k in keys if text(row.get(k))), '')
    reference=first('Reference','Original reference','Citation','reference')
    provider=first('Provider','Source','Model / source','Journal')
    title=first('Title','title') or (reference if reference and not reference.startswith(('{','[')) else provider+' record')
    return record(Author=first('Author','Authors','author'),Year=first('Year','year'),Title=title,
                  Provider=provider,Version=first('Model / version','Model / class','ECOSAR version','API version','Version'),
                  DOI=first('DOI','doi'),URL=first('Record URL','Source URL','URL','url'),
                  Accessed=first('Accessed (UTC)','Accessed UTC','Accessed','Retrieved'),Type=kind,
                  Context=' · '.join(filter(None,[first('Compound'),first('Property','Parameter / model','Endpoint'),first('Group','Organism')])),
                  **{'Original reference':reference,'Licence / attribution':first('Licence / attribution','License','Licence')})


def merge(existing,incoming):
    result={r['ID']:dict(r) for r in existing}
    for row in incoming:
        if row['ID'] in result:
            previous=result[row['ID']]
            contexts=list(dict.fromkeys(part for value in [previous.get('Context',''),row.get('Context','')] for part in value.split('; ') if part))
            previous['Context']='; '.join(contexts)
        else:result[row['ID']]=dict(row)
    return list(result.values())


def collect(S):
    """Only persisted evidence and methods references; available website directories are not usage evidence."""
    rows=[]
    for key in ('ep_base','pp_table'):
        frame=S.get(key)
        if isinstance(frame,pd.DataFrame) and 'Property evidence' in frame:
            for _,r in frame.iterrows():
                try:ledger=json.loads(text(r['Property evidence']) or '[]')
                except (ValueError,TypeError):continue
                if isinstance(ledger,list):rows.extend(source(v) for v in ledger if isinstance(v,dict))
    from jilfema import episuite,toolbox
    for frame in (episuite.properties(S.get('ep_epi_records',[])),episuite.toxicity(S.get('ep_epi_records',[])),toolbox.records_table(S.get('tb_records',[]))):
        rows.extend(source(r) for r in frame.to_dict('records'))
    for key in ('ec_extra_records','ec_source_records','moa_records'):
        rows.extend(source(r) for r in S.get(key,[]) if isinstance(r,dict))
    for key in ('seq_source_metadata','seq_online_reference_metadata','bio_ph_assays','bio_ph_readouts','bio_ph_protocol','bio_literature','nt_ann','df'):
        value=S.get(key)
        def walk(obj,depth=0):
            if depth>6:return
            if isinstance(obj,pd.DataFrame):
                if any(c in obj for c in ('Reference','Source URL','DOI','URL')):
                    keys=[c for c in ['Author','Authors','Year','Title','Provider','Source','Version','DOI','Source URL','URL','Reference','Accessed (UTC)','Compound','Property','Endpoint','Group'] if c in obj]
                    unique=obj[keys].apply(lambda col:col.map(text)).drop_duplicates()
                    for r in unique.to_dict('records'):yield from walk(r,depth+1)
            elif isinstance(obj,dict):
                if any(text(obj.get(k)) for k in ('Reference','Source URL','DOI','URL')):
                    yield source(obj,'Data / model source')
                else:
                    for v in obj.values():yield from walk(v,depth+1)
            elif isinstance(obj,(list,tuple)):
                for v in obj:yield from walk(v,depth+1)
        rows.extend(walk(value))
    # Original method citations remain unparsed and editable rather than guessed into author/year fields.
    from jilfema import methods
    _,references=methods.write(S)
    rows.extend(record(Title=ref,Type='Method reference',**{'Original reference':ref}) for ref in references)
    return merge([],rows)


def software():
    from jilfema import __author__,__version__,__copyright__
    rows=[record(Author=__author__,Year='2026',Title='JILFEMA',Version=__version__,Type='Software',**{'Licence / attribution':__copyright__})]
    for package in ['streamlit','pandas','numpy','scipy','statsmodels','scikit-learn','plotly','openpyxl','python-docx','reportlab','kaleido','pillow','pyteomics','psims','lxml','matplotlib','rdkit','pypdfium2','biopython']:
        try:info=metadata.metadata(package);version=metadata.version(package)
        except metadata.PackageNotFoundError:continue
        urls=info.get_all('Project-URL') or []
        url=info.get('Home-page','') or next((u.split(',',1)[1].strip() for u in urls if ',' in u),'')
        licence=info.get('License-Expression','') or (info.get('License','').splitlines() or [''])[0]
        rows.append(record(Author=info.get('Author','') or info.get('Author-email',''),Title=info.get('Name',package),Version=version,URL=url,
                           Type='Installed software',Context='Installed dependency; review whether used in this analysis',**{'Licence / attribution':licence}))
    return rows


def format_reference(row,style='APA-style draft'):
    author=text(row.get('Author'));year=text(row.get('Year')) or 'n.d.';title=text(row.get('Title')) or 'Untitled source'
    version=text(row.get('Version'));provider=text(row.get('Provider'))
    title+=f' (Version {version})' if version else ''
    if style=='APA-style draft':
        parts=[f"{author.rstrip('.')}. ({year}). {title.rstrip('.')}." if author else f"{title.rstrip('.')}. ({year})."]
    else:parts=['. '.join(filter(None,[author,title,year]))+'.']
    if provider and provider!=author:parts.append(provider+'.')
    doi=text(row.get('DOI'));url=text(row.get('URL'))
    if doi:
        doi=re.sub(r'^(?:https?://(?:dx\.)?doi\.org/|doi:\s*)','',doi,flags=re.I)
        parts.append('https://doi.org/'+doi)
    elif url:parts.append(url)
    if text(row.get('Accessed')):parts.append('Retrieved '+text(row['Accessed']))
    return ' '.join(parts)


def bibliography(rows,style='APA-style draft'):
    selected=[r for r in rows if r.get('Include',True)]
    selected.sort(key=lambda r:(text(r.get('Author')) or text(r.get('Title'))).casefold())
    lines=[format_reference(r,style) for r in selected]
    if style=='Numbered reference list':lines=[f'{i}. {line}' for i,line in enumerate(lines,1)]
    return '\n\n'.join(lines)

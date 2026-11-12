"""Optional public sequence, assay-observation and phenotype-literature retrieval.

Only explicit queries/accessions are sent. Records keep their source identifiers,
access dates and links; neither assay hits nor sequence similarity imply phenotype.
"""
import io
import re
import time
import threading
import urllib.parse
import urllib.error
from datetime import datetime, timezone
import pandas as pd
from jilfema import online

EUTILS = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
DATABASES = {'Nucleotide': 'nuccore', 'Protein': 'protein'}
_NCBI_LOCK = threading.Lock()
_NCBI_LAST = 0.0


def stamp(source, identifier, url):
    date = datetime.now(timezone.utc).isoformat(timespec='seconds')
    return {'Source': source, 'Source URL': url, 'Accessed (UTC)': date,
            'Reference': f'{source}, {identifier}. {url}. Accessed {date}.'}


def _get(endpoint, response_format='json', **params):
    global _NCBI_LAST
    if not online.enabled():
        raise online.OnlineOff('Enable Online look-ups first.')
    # NCBI permits 3 requests/second without an API key; share spacing across sessions.
    with _NCBI_LOCK:
        pause = 0.4 - (time.monotonic() - _NCBI_LAST)
        if pause > 0:
            time.sleep(pause)
        _NCBI_LAST = time.monotonic()
    return online.fetch(EUTILS + endpoint + '?' + urllib.parse.urlencode({'tool':'JILFEMA', **params}),
                        response_format=response_format)


def search_sequences(query, database='nuccore', limit=20, max_length=10000):
    if database not in DATABASES.values():
        raise ValueError('Choose nucleotide or protein records.')
    if not str(query).strip() or not 1 <= int(limit) <= 50 or not 1 <= int(max_length) <= 100000:
        raise ValueError('Enter a query, 1–50 results and a maximum length of 1–100,000.')
    term = f'({query.strip()}) AND 1:{int(max_length)}[SLEN]'
    result = _get('esearch.fcgi', db=database, term=term, retmax=int(limit), retmode='json')['esearchresult']
    ids = result.get('idlist', [])
    rows = []
    if ids:
        summary = _get('esummary.fcgi', db=database, id=','.join(ids), retmode='json')['result']
        for uid in ids:
            record = summary.get(uid, {})
            if not record:
                continue
            accession = record.get('accessionversion') or record.get('caption') or uid
            url = f'https://www.ncbi.nlm.nih.gov/{database}/{urllib.parse.quote(str(accession))}'
            rows.append({'UID':uid, 'Accession':accession, 'Title':record.get('title',''),
                         'Length':record.get('slen'), 'Taxonomy ID':record.get('taxid',''),
                         'Database':database, **stamp('NCBI '+database, accession, url)})
    return rows, {'Total matching records':int(result.get('count', 0)), 'Effective query':term}


def fetch_sequences(ids, database='nuccore'):
    ids = list(dict.fromkeys(str(v).strip() for v in ids))
    if database not in DATABASES.values() or not 1 <= len(ids) <= 20 or any(not re.fullmatch(r'[A-Za-z0-9_.]+', v) for v in ids):
        raise ValueError('Select 1–20 valid accession IDs or record UIDs.')
    text = _get('efetch.fcgi', response_format='text', db=database, id=','.join(ids),
                rettype='gb' if database=='nuccore' else 'gp', retmode='text')
    from Bio import SeqIO
    parsed = list(SeqIO.parse(io.StringIO(text),'genbank'))
    if not parsed:
        raise ValueError('NCBI returned no readable sequence records.')
    if len(parsed)>20 or any(len(r.seq)>100000 for r in parsed) or sum(len(r.seq) for r in parsed)>500000:
        raise ValueError('Download exceeds the local workflow limit: 100,000 symbols per sequence, 500,000 total.')
    records, metadata = [], []
    for r in parsed:
        # Retain downloaded accession.version exactly; no interpretation of phenotype.
        sequence=str(r.seq).upper()
        normalization='RNA U converted to T for local analysis' if database=='nuccore' and 'U' in sequence else ''
        records.append((r.id,r.description,sequence.replace('U','T') if database=='nuccore' else sequence))
        qualifiers = next((f.qualifiers for f in r.features if f.type=='source'), {})
        url=f'https://www.ncbi.nlm.nih.gov/{database}/{urllib.parse.quote(r.id)}'
        metadata.append({'Accession':r.id,'Description':r.description,'Length':len(r.seq),
                         'Organism':r.annotations.get('organism',''),
                         'Strain':'; '.join(qualifiers.get('strain',[])),
                         'Isolate':'; '.join(qualifiers.get('isolate',[])), 'Analysis normalization':normalization,
                         'Database':database, **stamp('NCBI '+database,r.id,url)})
    from jilfema.seq import to_fasta
    return {'records':records,'metadata':metadata,'genbank':text,'fasta':to_fasta(records)}


def _table(js):
    table=js.get('Table', {})
    columns=table.get('Columns',{}).get('Column',[])
    rows=table.get('Row',[])
    if not columns:
        return pd.DataFrame()
    return pd.DataFrame([r.get('Cell',[]) for r in rows], columns=columns)


def assay_observations(cid):
    if not re.fullmatch(r'[1-9]\d*', str(cid)):
        raise ValueError('Enter a positive PubChem CID.')
    try:
        result=_table(online.fetch(f'{online.PUBCHEM}/compound/cid/{cid}/assaysummary/JSON'))
    except urllib.error.HTTPError as exc:
        if exc.code == 404:
            return pd.DataFrame()
        raise
    if result.empty:
        return result
    # Original activity strings and units are preserved, including qualifiers and missing values.
    result['Record context']='Assay observation; inspect protocol before interpreting organism phenotype'
    if 'AID' in result:
        sources=[stamp('PubChem BioAssay',f'AID {aid}',f'https://pubchem.ncbi.nlm.nih.gov/bioassay/{aid}') for aid in result['AID']]
        for col in ('Source','Source URL','Accessed (UTC)','Reference'):
            result[col]=[r[col] for r in sources]
    return result


def assay_description(aid):
    if not re.fullmatch(r'[1-9]\d*',str(aid)):
        raise ValueError('Enter a positive assay ID.')
    js=online.fetch(f'{online.PUBCHEM}/assay/aid/{aid}/description/JSON')
    return {'description':js, **stamp('PubChem BioAssay',f'AID {aid}',f'https://pubchem.ncbi.nlm.nih.gov/bioassay/{aid}')}


def search_literature(query, limit=20):
    if not str(query).strip() or not 1 <= int(limit) <= 50:
        raise ValueError('Enter a phenotype/organism query and request 1–50 records.')
    result=_get('esearch.fcgi',db='pubmed',term=str(query).strip(),retmax=int(limit),retmode='json')['esearchresult']
    ids=result.get('idlist',[])
    if not ids:
        return [],int(result.get('count',0))
    summary=_get('esummary.fcgi',db='pubmed',id=','.join(ids),retmode='json')['result']
    rows=[]
    for uid in ids:
        r=summary.get(uid,{})
        if not r:
            continue
        doi=next((v['value'] for v in r.get('articleids',[]) if v.get('idtype')=='doi'),'')
        rows.append({'PMID':uid,'Title':r.get('title',''),'Authors':'; '.join(a.get('name','') for a in r.get('authors',[])),
                     'Journal':r.get('fulljournalname',r.get('source','')),'Date':r.get('pubdate',''),'DOI':doi,
                     'Evidence type':'Literature record; effects not extracted or verified',
                     **stamp('PubMed',f'PMID {uid}',f'https://pubmed.ncbi.nlm.nih.gov/{uid}/')})
    return rows,int(result.get('count',0))


def assay_readouts(aid, sid):
    """Detailed provider fields for ONE selected substance, without endpoint/unit inference."""
    import json
    if not all(re.fullmatch(r'[1-9]\d*',str(v)) for v in (aid,sid)):
        raise ValueError('Enter positive assay and substance IDs.')
    js=online.fetch(f'{online.PUBCHEM}/assay/aid/{aid}/JSON?sid={sid}')
    submit=js.get('PC_AssaySubmit',{})
    submits=submit if isinstance(submit,list) else [submit]
    source=stamp('PubChem BioAssay',f'AID {aid}, SID {sid}',f'https://pubchem.ncbi.nlm.nih.gov/bioassay/{aid}')
    rows=[]
    for record in submits:
        descr=record.get('assay',{}).get('descr',{})
        definitions={int(r['tid']):r for r in descr.get('results',[]) if 'tid' in r}
        depositor=descr.get('aid_source',{}).get('db',{})
        for data in record.get('data',[]):
            if str(data.get('sid'))!=str(sid):
                continue
            for field in data.get('data',[]):
                tid=field.get('tid'); definition=definitions.get(tid,{})
                value=field.get('value',{})
                # Keep text/qualifiers and numeric values separately; no missing-to-zero conversion.
                numeric=value.get('fval',value.get('ival'))
                if not isinstance(numeric,(int,float)) or isinstance(numeric,bool):
                    numeric=None
                text=value.get('sval')
                if text is None:
                    text=str(numeric) if numeric is not None else json.dumps(value,ensure_ascii=False)
                rows.append({'AID':str(aid),'SID':str(sid),'Assay name':descr.get('name',''),
                             'Result ID':tid,'Result name':definition.get('name',f'Result {tid}'),
                             'Reported text':str(text),'Numeric value':numeric,
                             'Result definition':json.dumps(definition,ensure_ascii=False),
                             'Depositor':depositor.get('name',''),
                             'Depositor assay ID':depositor.get('source_id',{}).get('str',depositor.get('source_id',{}).get('id','')),
                             'Study PMIDs':'; '.join(str(v['xref']['pmid']) for v in descr.get('xref',[]) if 'pmid' in v.get('xref',{})),
                             'Study DOI':'; '.join(v.split(':',1)[1].strip() for v in descr.get('comment',[]) if str(v).startswith('DOI:')),**source})
    return {'rows':rows,'raw':js,**source}

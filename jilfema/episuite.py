"""Opt-in EPI Web Suite adapter. Preserve ECOSAR classes, endpoints and source inputs."""
import datetime as dt
import hashlib
import io
import json
import re
import urllib.parse

import numpy as np
import pandas as pd

BASE = 'https://episuite.dev'
MODULES = 'logKow,waterSolubilityFromLogKow,logKoc,bioconcentration,biodegradationRate,ecosar.organics'
EXTENDED_MODULES='physicalProperties,henrysLawConstant,logKoa,atmosphericHalfLife,waterVolatilization,fishBiotransformationRate,hydrolysis'
FLAGS = {'aboveWaterSolubility':'Above water solubility; no effects at saturation (NES) may apply',
         'aboveLogKowCutoff':'Above endpoint log Kow cutoff; outside model domain',
         'acuteToChronicRatioApplied':'Estimated using acute-to-chronic ratio (ACR)'}


def fingerprint(row):
    return hashlib.sha256(str(row.get('SMILES','')).encode()).hexdigest()


def now():
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec='seconds')


def identity_note(payload, row):
    """Reject a different connectivity; disclose unspecified stereo in the EPI database."""
    from rdkit import Chem
    supplied=Chem.MolFromSmiles(str(row.get('SMILES','')))
    returned=Chem.MolFromSmiles(str(payload.get('chemicalProperties',{}).get('smiles','')))
    if supplied is None or returned is None:raise ValueError('A valid returned structure is required to verify EPI compound identity.')
    a,b=Chem.MolToInchiKey(supplied),Chem.MolToInchiKey(returned)
    if a[:14]!=b[:14]:raise ValueError('EPI returned a different chemical connectivity; results were not attached.')
    return 'Same connectivity; stereochemistry differs or is unspecified in the EPI record. Review identity.' if a!=b else 'Structure identity matched'


def lookup(row, prefer_cas=True, overrides=False, opener=None, extended=False):
    from jilfema import online
    from jilfema.ms.props import cas_ok
    params={'modules':MODULES+(','+EXTENDED_MODULES if extended else '')}
    cas=str(row.get('CAS No','')).strip()
    if prefer_cas and cas_ok(cas):params['cas']=cas
    else:params['smiles']=str(row['SMILES'])
    if overrides:
        for key,field,multiplier in [('logKow','Log Kow',1),('waterSolubilityMgPerL','Water solubility (mol/L)',float(row['Molecular weight (g/mol)'])*1000)]:
            val=row.get(field)
            if pd.notna(val) and np.isfinite(float(val)):params[key]=float(val)*multiplier
    url=BASE+'/api/submit?'+urllib.parse.urlencode(params)
    payload=online.fetch(url,opener=opener)
    if not isinstance(payload,dict) or 'chemicalProperties' not in payload:raise ValueError('The service did not return an EPI result document.')
    try:info=online.fetch(BASE+'/api',opener=opener)
    except Exception:info={}
    result=envelope(payload,row,url,info.get('info',{}).get('version','Unspecified'))
    result['Service status']=info.get('x-epi-status','Unspecified')
    return result


def envelope(payload,row,url='',version='Unspecified',accessed=None):
    note=identity_note(payload,row)
    return {'format':'JILFEMA EPI evidence 1','Compound':str(row['Compound']),'Structure fingerprint':fingerprint(row),
            'Accessed (UTC)':accessed or now(),'Source URL':url or BASE,'API version':version,'Identity check':note,'payload':payload}


def matched(records,base):
    current={str(r['Compound']):fingerprint(r) for _,r in base.iterrows()}
    return [r for r in records if current.get(r['Compound'])==r.get('Structure fingerprint')]


def _number(value):
    try:
        n=float(value)
        return n if np.isfinite(n) else np.nan
    except (TypeError,ValueError):return np.nan


def _meta(record):
    p=record['payload'];cp=p.get('chemicalProperties',{})
    output=str(p.get('ecosar',{}).get('output',''))
    version=re.search(r'ECOSAR[^\n]{0,30}?(?:v(?:ersion)?\s*)([0-9.]+)',output,re.I)
    return {'Compound':record['Compound'],'CAS':cp.get('cas') or '', 'SMILES':cp.get('smiles') or '',
            'Source':'EPI Web Suite / ECOSAR','Source URL':record['Source URL'],
            'Accessed (UTC)':record['Accessed (UTC)'],'API version':record['API version'],
            'Identity check':record['Identity check'],'Evidence type':'Predicted',
            'ECOSAR version':version[1] if version else 'Not supplied by source; see raw output'}


def toxicity(records):
    rows=[]
    for record in records:
        p=record['payload'];module=p.get('ecosar',{})
        if not isinstance(module,dict):continue
        alerts=module.get('alerts') or []
        for item in module.get('modelResults',[]):
            unit=item.get('unit') or 'mg/L'
            val=_number(item.get('concentration'))
            if unit not in ('mg/L','mg/l') or not np.isfinite(val) or val<=0:continue
            flags=item.get('flags') or []
            if isinstance(flags,str):flags=[flags]
            rows.append(_meta(record)|{'ECOSAR class':item.get('qsarClass',''),'Organism':item.get('organism',''),
                'Duration':item.get('duration',''),'Endpoint':item.get('endpoint',''), 'Concentration (mg/L)':val,
                'Max log Kow':_number(item.get('maxLogKow')),'Warnings':'; '.join(FLAGS.get(f,str(f)) for f in flags),
                'Raw flags':json.dumps(flags),'Model alerts':json.dumps(alerts,ensure_ascii=False),
                'Import note':record.get('Import note',''),
                'EPI selected log Kow':p.get('logKow',{}).get('selectedValue',{}).get('value'),
                'EPI selected solubility (mg/L)':p.get('waterSolubilityFromLogKow',{}).get('selectedValue',{}).get('value')})
    return pd.DataFrame(rows)


def properties(records):
    rows=[]
    for record in records:
        p=record['payload']
        for key,prop,unit in [('logKow','Log Kow','dimensionless'),('waterSolubilityFromLogKow','Water solubility','mg/L'),('logKoc','Log Koc','dimensionless'),('meltingPoint','Melting point','celsius'),('boilingPoint','Boiling point','celsius'),('vaporPressure','Vapour pressure','mmHg'),('henrysLawConstant',"Henry's law constant",'atm-m3/mol'),('logKoa','Log Koa','dimensionless'),('atmosphericHalfLife','Atmospheric half-life','hours')]:
            module=p.get(key,{})
            if not isinstance(module,dict):continue
            observations=[('Selected',module.get('selectedValue')) ,('Estimated',module.get('estimatedValue'))]
            observations += [('Packaged evidence',v) for v in module.get('experimentalValues',[])]
            for role,ob in observations:
                if not isinstance(ob,dict) or not np.isfinite(_number(ob.get('value'))):continue
                rows.append(_meta(record)|{'Property':prop,'Value':float(ob['value']),'Units':ob.get('units') or unit,
                    'Role':role,'Evidence type':ob.get('valueType','Unspecified'),'Model / source':ob.get('source',''),
                    'Reference':'; '.join(str(ob[k]) for k in ('author','year','reference','method','source') if ob.get(k) is not None)})
        bcf=p.get('bioconcentration',{})
        if isinstance(bcf,dict):
            for key,prop,unit in [('bioconcentrationFactor','BCF','L/kg'),('logBioconcentrationFactor','Log BCF','dimensionless'),('bioaccumulationFactor','BAF','L/kg')]:
                if np.isfinite(_number(bcf.get(key))):rows.append(_meta(record)|{'Property':prop,'Value':float(bcf[key]),'Units':unit,'Role':'Estimated','Model / source':'BCFBAF','Reference':'EPI Web Suite BCFBAF; see raw model output'})
            for key,prop,unit,role in [('logBioaccumulationFactor','Log BAF','dimensionless','Estimated'),
                    ('biotransformationHalfLife','Fish biotransformation half-life','days','Estimated'),
                    ('experimentalBioconcentrationFactor','BCF','L/kg','Packaged experimental'),
                    ('experimentalLogBioconcentrationFactor','Log BCF','dimensionless','Packaged experimental')]:
                if np.isfinite(_number(bcf.get(key))):rows.append(_meta(record)|{'Property':prop,'Value':float(bcf[key]),'Units':unit,'Role':role,'Evidence type':'Predicted' if role=='Estimated' else 'Packaged evidence (review)','Model / source':'BCFBAF','Reference':json.dumps(bcf.get('experimentalEvidence',{})) if role!='Estimated' else 'EPI Web Suite BCFBAF'})
            for item in bcf.get('arnotGobasBcfBafEstimates',[]):
                title=str(item.get('title','Arnot–Gobas estimate'))
                for key,label,unit in [('value',title.replace('Log ',''),item.get('unit','L/kg wet-wt')),('logValue',title,'dimensionless')]:
                    if np.isfinite(_number(item.get(key))):rows.append(_meta(record)|{'Property':label,'Value':float(item[key]),'Units':unit,'Role':'Estimated','Model / source':'BCFBAF / Arnot–Gobas','Reference':'EPI Web Suite; trophic level and zero-biotransformation assumptions retained in property name'})
        for module,key,prop,unit in [('waterVolatilization','riverHalfLifeHours','Model-river volatilisation half-life','hours'),('waterVolatilization','lakeHalfLifeHours','Model-lake volatilisation half-life','hours'),('fishBiotransformationRate','halfLifeDays','Fish biotransformation half-life (detailed model)','days')]:
            value=_number((p.get(module) or {}).get(key))
            if np.isfinite(value):rows.append(_meta(record)|{'Property':prop,'Value':value,'Units':unit,'Role':'Estimated','Model / source':module,'Reference':'EPI Web Suite; conditions and assumptions in raw module output'})
        bio=p.get('biodegradationRate',{})
        if isinstance(bio,dict):
            for model in bio.get('models',[]):
                val=_number(model.get('calculatedValue',model.get('nativeValue')))
                if np.isfinite(val):rows.append(_meta(record)|{'Property':model.get('shortName','BIOWIN'), 'Value':val,'Units':'model score','Role':'Estimated','Model / source':model.get('name',''),'Reference':model.get('interpretation','')})
    return pd.DataFrame(rows)


def import_json(data,base):
    """Our evidence bundle or a canonical EPI aggregate result; attach by verified structure."""
    doc=json.loads(data)
    items=doc if isinstance(doc,list) else [doc]
    records=[]
    for item in items:
        source=item.get('payload',item)
        for _,row in base.iterrows():
            try:rec=envelope(source,row,item.get('Source URL',''),item.get('API version','Unspecified'),item.get('Accessed (UTC)'))
            except ValueError:continue
            if item.get('Compound') and item['Compound']!=row['Compound']:continue
            records.append(rec)
    if not records:raise ValueError('No uploaded EPI structures match the current compounds.')
    return records


def import_csv(data,base):
    """Read ECOSAR CSV exported by EPI Web Suite, retaining original flags and class rows."""
    frame=pd.read_csv(io.StringIO(data.decode('utf-8-sig'))).fillna('')
    required={'SMILES','QSAR Class','Organism','Duration','Endpoint','Concentration (mg/L)'}
    if not required<=set(frame):raise ValueError('Use the EPI Web Suite ECOSAR CSV export, with columns: '+', '.join(sorted(required)))
    records=[]
    for smiles,group in frame.groupby('SMILES',sort=False):
        if not smiles:continue
        payload={'chemicalProperties':{'smiles':smiles,'cas':str(group.iloc[0].get('CAS',''))},'ecosar':{'modelResults':[]},'logKow':{'selectedValue':{}},'waterSolubilityFromLogKow':{'selectedValue':{}}}
        for column,key in [('Selected Log Kow','logKow'),('Selected Water Solubility','waterSolubilityFromLogKow')]:
            value=_number(group.iloc[0].get(column))
            if np.isfinite(value):payload[key]['selectedValue']={'value':value,'valueType':'UNSPECIFIED (CSV import)'}
        for _,r in group.iterrows():
            flags=str(r.get('Flags','')).strip()
            try:parsed=json.loads(flags) if flags.startswith('[') else [s.strip() for s in flags.split(',') if s.strip()]
            except ValueError:parsed=[flags]
            payload['ecosar']['modelResults'].append({'qsarClass':r['QSAR Class'],'organism':r['Organism'],'duration':r['Duration'],
                'endpoint':r['Endpoint'],'concentration':r['Concentration (mg/L)'],'maxLogKow':r.get('Max Log Kow'),'flags':parsed})
        for _,row in base.iterrows():
            try:rec=envelope(payload,row)
            except ValueError:continue
            rec['Import note']='ECOSAR CSV import; retrieval date/version and full EPI inputs unavailable. Timestamp is import time.'
            records.append(rec)
    if not records or toxicity(records).empty:raise ValueError('No valid ECOSAR rows with matching chemical structures were found.')
    return records

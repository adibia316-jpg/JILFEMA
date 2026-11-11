"""Resolve a local sample list to data files without loading spectra during preview."""
from dataclasses import dataclass
import hashlib
import os
from pathlib import Path, PureWindowsPath
import pandas as pd
from jilfema.ms.seqimport import parse_sample_list

EXTENSIONS = ('.mzml', '.mzxml', '.mzml.gz', '.mzxml.gz', '.raw', '.d', '.wiff', '.wiff2')


def _portable(text):
    return str(text).strip().strip('"').replace('\\','/')


def _absolute(text):
    return Path(text).is_absolute() or PureWindowsPath(text).is_absolute()


def _supported(path):
    return path.name.lower().endswith(EXTENSIONS) and (path.is_file() or path.name.lower().endswith(('.raw','.d')) and path.is_dir())


@dataclass
class SequencePlan:
    list_path: str
    sha256: str
    rows: pd.DataFrame

    @property
    def ready(self):
        active=self.rows[self.rows.Type!='Skip']
        return not active.empty and active.Status.eq('Found').all()

    def batch(self):
        if not self.ready:
            raise ValueError('Resolve missing or ambiguous active files before loading the sequence.')
        rows=self.rows[self.rows.Type!='Skip'].copy()
        paths=rows['Resolved path'].tolist()
        names=[Path(path).name for path in paths]
        if len(set(n.casefold() for n in names))!=len(names):
            raise ValueError('Batch data filenames must be unique; use distinct injection filenames.')
        samples=pd.DataFrame({'File':names,'Sample name':rows['Sample name'].to_numpy(),
                              'Type':rows.Type.to_numpy(),'Level':rows.Level.to_numpy(),
                              'Dilution factor':rows['Dilution factor'].to_numpy(),
                              'Internal standard':'','Subtract blank':True})
        return paths,samples


def resolve_sequence(list_path, data_folder=None):
    source=Path(_portable(list_path)).expanduser()
    if not source.is_file():
        raise ValueError('Sample list not found on this computer.')
    if source.suffix.lower() not in ('.csv','.txt','.tsv','.xlsx'):
        raise ValueError('Use an exported CSV, TXT, TSV or XLSX sample list. Export native instrument lists first.')
    data=source.read_bytes()
    parsed=parse_sample_list(data,source.name,require_types=False)
    override=Path(_portable(data_folder)).expanduser() if data_folder and str(data_folder).strip() else None
    if override is not None and not override.is_dir():
        raise ValueError('The data-folder override does not exist on this computer.')
    anchors=[override] if override is not None else [source.parent,source.parent/'Data',source.parent.parent/'Data']
    directory_cache={}

    def matches(candidate):
        """Exact filename wins; extension-free references must identify only one format."""
        if candidate.exists() and _supported(candidate):
            return [candidate.resolve()]
        parent=candidate.parent
        if not parent.is_dir():
            return []
        key=str(parent.resolve())
        if key not in directory_cache:
            directory_cache[key]=[p for p in parent.iterdir() if _supported(p)]
        wanted=candidate.name.casefold()
        exact=[p.resolve() for p in directory_cache[key] if p.name.casefold()==wanted]
        if exact:
            return exact
        if wanted.endswith(EXTENSIONS):
            return []
        return [p.resolve() for p in directory_cache[key]
                if p.name.casefold() in {wanted+ext for ext in EXTENSIONS}]

    records=[]
    for _,row in parsed.iterrows():
        rec=row.to_dict()
        if row.Type=='Skip':
            rec.update({'Status':'Skipped','Resolved path':'','Resolution':'not loaded'})
            records.append(rec)
            continue
        raw=_portable(row['Source file'])
        folder=_portable(row['Source folder'])
        direct=[]
        if override is None:
            if _absolute(raw):
                direct += matches(Path(raw))
            elif folder:
                parent=Path(folder) if _absolute(folder) else source.parent/folder
                target=Path(raw).name.casefold()
                full_file=parent.name.casefold() in {target}|{target+ext for ext in EXTENSIONS}
                direct += matches(parent if full_file else parent/raw)
            else:
                direct += matches(source.parent/raw)
        else:
            relative=Path(raw).name if _absolute(raw) else raw
            direct += matches(override/relative)
        found={str(p):p for p in direct}
        resolution='listed path'
        if not found:
            resolution='data folder' if override else 'beside list / Data folder'
            for root in anchors:
                for path in matches(root/Path(raw).name):
                    found[str(path)]=path
        values=list(found)
        rec.update({'Status':'Found' if len(values)==1 else 'Ambiguous' if values else 'Missing',
                    'Resolved path':values[0] if len(values)==1 else '',
                    'Resolution':resolution if len(values)==1 else '; '.join(values)})
        records.append(rec)
    columns=list(parsed.columns)+['Status','Resolved path','Resolution']
    result=pd.DataFrame(records,columns=columns)
    if 'Dilution factor' not in result:
        result['Dilution factor']=1.
    result['Dilution factor']=result['Dilution factor'].fillna(1.)
    return SequencePlan(str(source.resolve()),hashlib.sha256(data).hexdigest(),result)

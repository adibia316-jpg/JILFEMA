"""Local sequence resolution, metadata fidelity and bounded upload staging."""
import hashlib
import io
from pathlib import Path
import sys
import tempfile
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import tomllib
from jilfema.limits import MAX_UPLOAD_MB, MAX_UPLOAD_BYTES
from jilfema.ms.sequence import resolve_sequence
from jilfema.ms.seqimport import parse_sample_list
from jilfema.ms.uploads import stage_upload


def rejects(fn):
    try: fn()
    except ValueError: return
    raise AssertionError('Invalid import accepted')


def test_upload_limit_and_chunked_staging():
    import launch
    config=tomllib.loads((Path(__file__).resolve().parents[1]/'.streamlit/config.toml').read_text())
    assert MAX_UPLOAD_MB==10240 and MAX_UPLOAD_BYTES==10*1024**3
    assert launch.FLAGS['server.maxUploadSize']==config['server']['maxUploadSize']==MAX_UPLOAD_MB
    class Upload(io.BytesIO):
        name='run.mzML'
        def getvalue(self): raise AssertionError('Whole-file bytes copy requested')
        def read(self,n=-1):
            assert 0<n<=7
            return super().read(n)
    data=b'abcdefghijklmno'
    with tempfile.TemporaryDirectory() as directory:
        upload=Upload(data);upload.seek(3)
        with stage_upload(upload,directory,64,7) as staged:
            path=Path(staged.path)
            assert path.read_bytes()==data and staged.sha256==hashlib.sha256(data).hexdigest()
        assert not path.exists() and upload.tell()==3
        try:
            with stage_upload(Upload(data),directory,10,7): pass
        except ValueError: pass
        else: raise AssertionError('Size limit ignored')
        assert not list(Path(directory).iterdir())
        with stage_upload(Upload(data),directory,64,7) as staged:
            staged.retain();retained=Path(staged.path)
        assert retained.exists()


def test_list_links_files_and_preserves_metadata():
    with tempfile.TemporaryDirectory() as directory:
        root=Path(directory);(root/'001.raw').mkdir();(root/'qc.mzML').write_text('test')
        sequence=root/'samples.csv'
        sequence.write_text('File Name,Sample Type,Sample ID,Level,Dil Factor,Group\n001,Cal Std,étude,0.5,2,control\nqc.mzML,QC,check,1,1,QC\nmissing,Skip,ignore,,1,\n')
        plan=resolve_sequence(sequence)
        assert plan.ready and plan.rows.Status.tolist()==['Found','Found','Skipped']
        paths,samples=plan.batch()
        assert [Path(p).name for p in paths]==['001.raw','qc.mzML']
        assert samples.Type.tolist()==['Standard','QC'] and samples.Level.tolist()==['0.5','1']
        assert samples['Sample name'].tolist()==['étude','check']
        assert samples['Dilution factor'].tolist()==[2,1]
        assert plan.sha256==hashlib.sha256(sequence.read_bytes()).hexdigest()


def test_moved_missing_and_ambiguous_files():
    with tempfile.TemporaryDirectory() as directory:
        root=Path(directory);(root/'Data').mkdir();data=root/'Data';(data/'sample.raw').mkdir()
        sequence=root/'samples.csv'
        sequence.write_text('File,Type\nC:\\Old\\sample.raw,Sample\n')
        assert resolve_sequence(sequence).ready  # Relocated list plus Data folder.
        override=root/'other';override.mkdir();(override/'sample.raw').mkdir()
        plan=resolve_sequence(sequence,override)
        assert plan.ready and plan.rows['Resolved path'].iloc[0]==str((override/'sample.raw').resolve())
        sequence.write_text('File,Type\nnot_found.raw,Sample\n')
        plan=resolve_sequence(sequence);assert not plan.ready and plan.rows.Status.iloc[0]=='Missing'
        rejects(plan.batch)
        (root/'a.raw').mkdir();(root/'a.mzML').write_text('test')
        sequence.write_text('File,Type\na,Sample\n')
        plan=resolve_sequence(sequence);assert not plan.ready and plan.rows.Status.iloc[0]=='Ambiguous'
        sequence.write_text('File,Type\na.raw,Sample\n')
        assert resolve_sequence(sequence).ready


def test_relative_paths_masslynx_layout_and_text_encodings():
    with tempfile.TemporaryDirectory() as directory:
        root=Path(directory);(root/'SampleDB').mkdir();(root/'Data').mkdir();(root/'Data'/'001.raw').mkdir()
        source=root/'SampleDB'/'sequence.csv'
        text='FILE_NAME,TYPE,FILE_TEXT\n001,Analyte,étude\n'
        for encoding in ['utf-8','utf-16','cp1252']:
            source.write_bytes(text.encode(encoding));plan=resolve_sequence(source)
            assert plan.ready and plan.rows['Sample name'].iloc[0]=='étude'
        source.write_text('Data File,Sample ID\n../Data/001.raw,study\n')
        plan=resolve_sequence(source);assert plan.ready and plan.rows.Type.iloc[0]=='Sample'
        source.write_text('File Name,Path,Sample Type\n001.raw,../Data,Unknown\n')
        assert resolve_sequence(source).ready


def test_excel_full_paths_skipped_duplicates_and_safe_cleanup():
    import pandas as pd
    from jilfema.ms.uploads import cleanup_uploaded_run
    with tempfile.TemporaryDirectory() as directory:
        root=Path(directory);data=root/'001.raw';data.mkdir()
        source=root/'sequence.xlsx'
        pd.DataFrame({'File Name':['001.raw'],'File Path':[str(data)],'Sample Type':['Unknown']}).to_excel(source,index=False)
        assert resolve_sequence(source).ready
        source=root/'sequence.csv';source.write_text('File,Type\n001.raw,Skip\n001.raw,Sample\n')
        plan=resolve_sequence(source)
        assert plan.ready and len(plan.batch()[0])==1
        source.write_text('File,Type\n001.raw,Sample\n001.raw,QC\n')
        rejects(lambda:resolve_sequence(source))
        class Run: pass
        local=root/'local.mzML';local.write_bytes(b'original')
        run=Run();run.path=str(local)
        assert not cleanup_uploaded_run(run) and local.exists()
        uploaded=root/'owned-upload.mzML';uploaded.write_bytes(b'upload')
        run._uploaded_backing_path=str(uploaded)
        assert cleanup_uploaded_run(run) and not uploaded.exists() and local.exists()


def test_compressed_runs_same_name_do_not_share_wrong_cache():
    import gzip
    import os
    import numpy as np
    from jilfema.ms.io import Run,Spectrum,write_mzml,read_run
    from jilfema.ms import lazy
    with tempfile.TemporaryDirectory() as directory:
        root=Path(directory);old_cache=lazy.CACHE_DIR
        lazy.CACHE_DIR=str(root/'cache')
        loaded=[]
        try:
            content=[]
            for scale in [1,2]:
                run=Run('synthetic',[Spectrum(mz=np.array([100.,200.]),intensity=scale*np.array([42.,7.]),
                                             rt=1.,ms_level=1,scan_id='scan=1')],'synthetic')
                xml=root/f'run{scale}.mzML';write_mzml(run,str(xml));content.append(xml.read_bytes())
            length=max(map(len,content))
            paths=[]
            for i,data in enumerate(content):
                folder=root/str(i);folder.mkdir();path=folder/'same.mzML.gz'
                path.write_bytes(gzip.compress(data+b' '*(length-len(data)),compresslevel=0,mtime=0))
                os.utime(path,ns=(1700000000123456789,1700000000123456789));paths.append(path)
            assert paths[0].stat().st_size==paths[1].stat().st_size
            for path in paths: loaded.append(read_run(str(path)))
            assert all(hasattr(run,'table') for run in loaded)
            assert loaded[0].path!=loaded[1].path
            np.testing.assert_allclose(loaded[0].spectra[0].intensity,[42.,7.])
            np.testing.assert_allclose(loaded[1].spectra[0].intensity,[84.,14.])
            file=root/'changing.mzML';file.write_bytes(b'unchanged-size')
            os.utime(file,ns=(1700000000000000000,1700000000000000000))
            before=lazy._cache_path(file)
            os.utime(file,ns=(1700000000000000000,1700000000000001000))
            assert before!=lazy._cache_path(file)
        finally:
            for run in loaded: run._reopen()
            lazy.CACHE_DIR=old_cache


def test_project_preserves_trace_level_numbers_and_nanosecond_times():
    import numpy as np
    import pandas as pd
    from jilfema import project,activity
    frame=pd.DataFrame({'concentration':[1e-12,1.1234567891234567,1e-18,-0.0,np.nan],
                        'time':pd.to_datetime(['2026-11-11T12:34:56.123456789']*5)})
    frame['nullable']=pd.Series([1e-12,None,1.2345678901234567,1e-18,0.],dtype='Float64')
    restored=project.df_from_json(project.df_to_json(frame))
    pd.testing.assert_frame_equal(frame,restored,check_exact=True)
    assert activity.fingerprint(frame)==activity.fingerprint(restored)
    frame.index=pd.Index([.1234567891234567,1e-12,1e-18,2.,3.],name='dose')
    pd.testing.assert_frame_equal(frame,project.df_from_json(project.df_to_json(frame)),check_exact=True)
    saved=project.read(project.build({'df':frame},'trace-level'))
    assert saved['manifest']['format']==2
    pd.testing.assert_frame_equal(frame,saved['df'],check_exact=True)
    # Old table payloads remain readable.
    import json
    old=json.loads(project.df_to_json(frame));old.pop('float_values');old.pop('float_index')
    assert len(project.df_from_json(json.dumps(old)))==len(frame)


if __name__=='__main__':
    for name,fn in list(globals().items()):
        if name.startswith('test_'):
            fn();print('passed:',name)

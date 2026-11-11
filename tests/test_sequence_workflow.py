"""Linked sample-list workflow through the actual import, quantitation and non-target pages."""
from pathlib import Path
import sys
import tempfile
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from streamlit.testing.v1 import AppTest
from jilfema.ms.demo import peak_inspection_run
from jilfema.ms.io import write_mzml


def test_linked_sample_list_navigation_and_metadata():
    with tempfile.TemporaryDirectory() as directory:
        root=Path(directory)
        for name in ['std.mzML','qc.mzML','sample.mzML']:
            write_mzml(peak_inspection_run(),str(root/name))
        sequence=root/'sample_list.csv'
        sequence.write_text('File Name,Sample Type,Sample ID,Level,Dil Factor,Group\nstd.mzML,Cal Std,standard,1,1,standards\nqc.mzML,QC,quality,1,1,QC\nsample.mzML,Unknown,effluent,,5,treated\n')
        at=AppTest.from_file(str(Path(__file__).resolve().parents[1]/'app.py'),default_timeout=60).run()
        assert not at.exception
        at.selectbox(key='nav_workflow').select('MS · targets & screening').run()
        at.radio(key='ms_src').set_value('Sample list → linked data files').run()
        at.text_input(key='seq_list_path').input(str(sequence)).run()
        assert not at.exception,[e.message for e in at.exception]
        at.button(key='seq_open_runs').click().run()
        assert len(at.session_state['ms_runs'])==3 and not at.exception
        at.button(key='seq_to_quant').click().run()
        assert not at.exception,[e.message for e in at.exception]
        assert at.selectbox(key='ms_function').value.startswith('📊 Quantitation batch')
        assert at.radio(key='qb_src').value.startswith('A sample list')
        samples=at.session_state['qb_samples']
        assert samples.Type.tolist()==['Standard','QC','Sample']
        assert samples['Dilution factor'].tolist()==[1,1,5]
        at.radio(key='ms_step').set_value('3 · Identify unknowns & suspects').run()
        assert not at.exception,[e.message for e in at.exception]
        info=at.session_state['nt_info'].set_index('Sample')
        assert info.loc['std.mzML','Type']=='Skip'
        assert info.loc['sample.mzML','Group']=='treated'
        assert not info.loc['std.mzML','Use']
        print('passed: linked list → open runs → target batch → non-target metadata')


if __name__=='__main__':
    test_linked_sample_list_navigation_and_metadata()

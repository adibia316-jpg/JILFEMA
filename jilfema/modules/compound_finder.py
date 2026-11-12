"""One online compound picker for property, prediction and MS workflows."""
import pandas as pd
import streamlit as st
from jilfema import compound_search as C, online

TITLE = '🌐 Find compounds online'


def picker(key='compound_search'):
    st.caption('Search beyond the built-in list using PubChem. Review identities and structures before use. '
               'A database hit is a candidate, not confirmation of a peak or a measured toxicity value.')
    if not online.enabled():
        st.info('Enable Online look-ups in sidebar → Online services to search. Offline lists remain available.')
        return []
    mode = st.selectbox('Search by', ['Name / CAS / PubChem CID', 'Formula', 'Neutral mass', 'Random examples'], key=key+'_mode')
    query = ''
    ppm = 5.0
    if mode == 'Random examples':
        st.caption('Exploratory examples sampled from CID 1–1,000,000, skipping missing entries. '
                   'This is not a representative environmental or whole-PubChem sample; some structures may '
                   'be unsuitable for the prediction models.')
    elif mode == 'Neutral mass':
        query = st.number_input('Neutral monoisotopic mass (Da), not ion m/z', min_value=0.0001, value=194.0804, format='%.4f', key=key+'_mass')
        ppm = st.number_input('Mass tolerance (±ppm)', 0.001, 10000.0, 5.0, key=key+'_ppm')
    else:
        query = st.text_area('Names / CAS / CID, one per line' if mode.startswith('Name') else 'Molecular formula',
                             key=key+'_query', placeholder='Caffeine\n58-08-2\nCID 2244' if mode.startswith('Name') else 'C8H10N4O2')
    count = st.number_input('Maximum compounds', 1, 25, 5, key=key+'_count') if not mode.startswith('Name') else 25
    if st.button('Search PubChem' if mode != 'Random examples' else 'Get random PubChem examples', key=key+'_go'):
        try:
            with st.spinner('Fetching compound identities from PubChem…'):
                rows, msgs = C.search(query, mode, count, ppm=ppm)
            st.session_state[key+'_results'] = rows
            st.session_state[key+'_messages'] = msgs
            st.session_state[key+'_description'] = f'{mode}: {query or "CID 1–1,000,000"}' + (f' ±{ppm:g} ppm' if mode == 'Neutral mass' else '')
            st.session_state[key+'_version'] = st.session_state.get(key+'_version', 0) + 1
        except Exception as exc:
            st.session_state[key+'_results'] = []
            st.session_state[key+'_messages'] = [f'Search failed: {exc}. Check the connection and try again.']
    for msg in st.session_state.get(key+'_messages', []):
        st.warning(msg)
    rows = st.session_state.get(key+'_results', [])
    if not rows:
        return []
    st.caption('Last completed search — '+st.session_state.get(key+'_description', ''))
    frame = pd.DataFrame(rows)
    frame.insert(0, 'Use', True)
    front = ['Use', 'Name', 'Formula', 'Identifier', 'Source URL', 'Accessed (UTC)', 'Reference']
    frame = frame[[c for c in front if c in frame] + [c for c in frame if c not in front]]
    edited = st.data_editor(frame, hide_index=True, disabled=list(frame.columns[1:]),
                            key=key+'_select_'+str(st.session_state.get(key+'_version', 0)),
                            column_config={'Source URL': st.column_config.LinkColumn('Source record', display_text='PubChem record')})
    chosen = edited.loc[edited['Use']].drop(columns='Use').to_dict('records')
    if not chosen:
        st.info('Select at least one compound using the Use column.')
        return []
    if st.button('Save selected to shared Online compounds list', key=key+'_save',
                 help='Available offline to MS candidate searches, suspect screening, transformation products and property/prediction input. Same-name entries in this list are updated.'):
        from jilfema.ms import compounds
        compounds.add_compounds(chosen, list_name='Online compounds')
        st.success('Saved. Select Online compounds in MS candidate / screening databases, or enter these names in the property and prediction pages.')
    with st.expander('References for selected compounds'):
        st.code('\n\n'.join(str(r.get('Reference', '')) for r in chosen), language=None)
    st.download_button('Download selected compounds (CSV)', pd.DataFrame(chosen).to_csv(index=False).encode(),
                       'online_compounds.csv', 'text/csv', key=key+'_csv')
    return chosen


def render():
    st.subheader(TITLE)
    rows = picker('finder')
    if rows:
        st.info('MS: select the saved Online compounds database in Peak explorer or Non-target screening. '
                'Ecotoxicology: choose Find compounds online in the prediction input, or save these compounds '
                'and type their names. Transformation products: saved compounds can be selected as parents. '
                'Target quantitation still requires a validated adduct, retention time and calibration method.')

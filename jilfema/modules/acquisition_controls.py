"""Shared explicit function-role controls for all fragment analysis pages."""
import streamlit as st


def function_roles(run, key, polarity=None, preferred_survey=None):
    S=st.session_state
    functions=sorted({s.function for s in run.spectra if s.ms_level==1
                      and (polarity is None or s.polarity==polarity)})
    survey_key=key+'_survey'
    basis=(preferred_survey,polarity)
    if S.get(key+'_basis')!=basis and preferred_survey in functions:
        S[survey_key]=preferred_survey
    S[key+'_basis']=basis
    if functions:
        if S.get(survey_key) not in functions:
            S[survey_key]=functions[0]
        survey=st.selectbox('Precursor survey function',functions,key=survey_key,format_func=lambda f:f'Function {f}')
    else:
        survey=None
        st.caption('No matching MS1 survey scans: precursor co-elution cannot be checked.')
    candidates=[f for f in functions if f!=survey]
    mse_key=key+'_mse'
    S[mse_key]=[f for f in S.get(mse_key,[]) if f in candidates]
    mse=st.multiselect('MSᴱ high-energy functions from your acquisition method',candidates,key=mse_key,
                       format_func=lambda f:f'Function {f}',
                       help='Leave empty for DDA/PRM/DIA MS2. Add MS1-level functions only when the method identifies them as high energy.')
    st.caption('Extra MS1 functions are not automatically treated as fragments; check the acquisition method.')
    return survey,mse


def survey_selection(key):
    c = st.columns(3)
    mode = c[0].selectbox("Survey function selection", ["Automatic per file", "Specify function"], key=key+"_mode")
    number = c[1].number_input("Survey function number", 0, 1000, 1, key=key+"_function", disabled=mode.startswith("Automatic"))
    pol = c[2].selectbox("Survey polarity", ["Automatic / all", "positive", "negative"], key=key+"_polarity")
    st.caption("For MSᴱ choose the low-energy survey function from the acquisition method. Function numbers "
               "do not identify collision energy universally. Select a polarity explicitly for mixed-polarity data.")
    return (int(number) if mode.startswith("Specify") else None), (None if pol.startswith("Automatic") else pol)

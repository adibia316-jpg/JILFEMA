"""EPI Web Suite evidence display; no local fallback masquerades as ECOSAR."""
import hashlib
import json
import pandas as pd
import plotly.graph_objects as go
import streamlit as st
from jilfema import episuite as E, online
from jilfema.common import show_fig


def colours(labels,key):
    from jilfema import plotkit as K
    with st.expander('Chart colours · palettes, shades and custom colours'):
        palette=st.selectbox('Colour palette',K.PALETTES,index=K.PALETTES.index('Tableau 10'),key=key+'_palette')
        mode=st.radio('Colour choice',['Palette','Custom colours'],horizontal=True,key=key+'_colour_mode')
        chosen=K.palette(palette,max(1,len(labels)))
        if mode=='Custom colours':
            cols=st.columns(min(4,max(1,len(labels))))
            for i,label in enumerate(labels):
                stable=hashlib.sha256(str(label).encode()).hexdigest()[:12]
                chosen[i]=cols[i%len(cols)].color_picker(str(label),chosen[i],key=key+'_custom_'+stable)
        st.caption('Continuous palettes provide shades of one or several colours. Custom colours override the palette.')
    return dict(zip(labels,chosen))


def render(base,labels=None):
    labels=labels or dict(zip(base.Compound,base.Compound))
    st.subheader('EPI Web Suite / ECOSAR results')
    st.caption('Requests go to episuite.dev only when you click Fetch. CAS lookup uses EPI’s packaged identity and '
               'property evidence; structure lookup can use different inputs and produce different values. '
               'No sample files are sent. All ECOSAR predictions remain separate from measured endpoints and the local model.')
    st.link_button('Open EPI Web Suite','https://episuite.dev/')
    selected=st.multiselect('Compounds to retrieve',base.Compound.tolist(),default=base.Compound.tolist()[:10],key='ep_epi_compounds')
    mode=st.radio('EPI identity input',['Prefer CAS when available','Use the supplied SMILES'],horizontal=True,key='ep_epi_identity')
    override=st.checkbox('Send current log Kow and solubility as explicit EPI input overrides',False,key='ep_epi_override',
                         help='Leave off to reproduce EPI default property selection. Turning on sends the displayed input values, not log D.')
    extended=st.checkbox('Also retrieve physical properties and additional fate models',False,key='ep_epi_extended',help='Adds melting/boiling point, vapour pressure, Henry constant, log Koa, atmospheric/volatilisation estimates and available hydrolysis information. Unsupported modules are disclosed.')
    if not online.enabled():st.info('Enable Online look-ups in Online services to fetch. Previously saved JSON/ECOSAR CSV can be imported offline.')
    if st.button('Fetch EPI Suite / ECOSAR predictions',type='primary',disabled=not online.enabled() or not selected,key='ep_epi_fetch'):
        records=st.session_state.get('ep_epi_records',[])
        errors=[]
        bar=st.progress(0.)
        for i,(_,row) in enumerate(base[base.Compound.isin(selected)].iterrows()):
            try:
                result=E.lookup(row,prefer_cas=mode.startswith('Prefer'),overrides=override,extended=extended)
                records=[r for r in records if r['Compound']!=row['Compound']]+[result]
            except Exception as exc:
                # A failed new request must not leave an old successful result labelled as the new run.
                records=[r for r in records if r['Compound']!=row['Compound']]
                errors.append(f'{row["Compound"]}: {exc}')
            bar.progress((i+1)/len(selected))
        bar.empty();st.session_state['ep_epi_records']=records;st.session_state['ep_epi_errors']=errors
    with st.expander('Import saved EPI results for offline use'):
        uploaded=st.file_uploader('EPI JSON or ECOSAR CSV',type=['json','csv'],key='ep_epi_upload')
        if uploaded is not None and st.button('Import EPI results',key='ep_epi_import'):
            try:
                imported=E.import_csv(uploaded.getvalue(),base) if uploaded.name.lower().endswith('.csv') else E.import_json(uploaded.getvalue(),base)
                names={r['Compound'] for r in imported}
                st.session_state['ep_epi_records']=[r for r in st.session_state.get('ep_epi_records',[]) if r['Compound'] not in names]+imported
                st.success('Referenced EPI results imported; no network request made.')
            except (ValueError,KeyError,TypeError) as exc:st.error(str(exc))
    for error in st.session_state.get('ep_epi_errors',[]):st.warning(error)
    saved=st.session_state.get('ep_epi_records',[])
    records=E.matched(saved,base)
    if len(records)<len(saved):st.warning('Some saved results belong to a different compound name/structure and are hidden. Fetch or import again.')
    if not records:
        st.info('Fetch or import EPI results. The app does not substitute local narcosis values for unavailable ECOSAR predictions.')
        return
    for r in records:
        if r.get('Import note'):st.caption(r['Import note'])
        if r.get('Service status')=='degraded':st.caption('The EPI service reports degraded availability. Review individual module outputs and errors.')
        for alert in (r['payload'].get('ecosar',{}).get('alerts') or []):st.warning(r['Compound']+': '+str(alert))
        if r['Identity check']!='Structure identity matched':st.info(r['Compound']+': '+r['Identity check'])
        for key,value in r['payload'].items():
            if isinstance(value,dict) and (value.get('error') or value.get('code')=='estimation_failed'):
                st.warning(f'{r["Compound"]} / {key}: {value.get("message") or value.get("error")}')
    provenance=pd.DataFrame([{k:r[k] for k in ('Compound','Source URL','API version','Accessed (UTC)','Identity check')} for r in records])
    with st.expander('Request provenance · exact inputs, versions and source outputs'):
        st.dataframe(provenance,hide_index=True)
        for r in records:
            with st.expander(r['Compound']+' · source model output'):
                st.json(r['payload'])
    tox=E.toxicity(records);props=E.properties(records)
    if not props.empty:
        st.subheader('EPI bioconcentration and environmental fate')
        compound=st.selectbox('Compound for fate summary',list(dict.fromkeys(props.Compound)),key='ep_epi_fate_compound')
        summary=props[props.Compound==compound]
        cards=st.columns(4)
        for card,(prop,role,label) in zip(cards,[('BCF','Estimated','BCF · EPI aggregate (L/kg)'),('BAF','Estimated','BAF · EPI aggregate (L/kg)'),('Log Koc','Selected','Log Koc · EPI selected'),('Log Kow','Selected','Log Kow · EPI selected')]):
            subset=summary[(summary.Property==prop) & (summary.Role==role)]
            card.metric(label,f'{subset.Value.iloc[0]:.4g}' if len(subset) else 'Not returned')
        st.caption('BCF and BAF are distinct. The detailed table retains regression and Arnot–Gobas variants, trophic levels and biotransformation assumptions separately. Fish biotransformation half-life is not an environmental degradation half-life.')
        for r in records:
            hydro=(r['payload'].get('hydrolysis') or {})
            if hydro.get('disposition')=='detected-only':st.info(r['Compound']+': HYDROWIN detected a hydrolysable group but cannot estimate rates for this structure. No hydrolysis half-life is invented.')
        with st.expander('EPI fate and property evidence · selected, estimated and packaged values',expanded=True):
            front=['Compound','Property','Value','Units','Role','Evidence type','Model / source','Reference']
            ordered=props[[c for c in front if c in props]+[c for c in props if c not in front]]
            st.dataframe(ordered,hide_index=True,column_config={'Value':st.column_config.NumberColumn(format='%.5g'),'Source URL':st.column_config.LinkColumn('Source record')})
            st.download_button('Download EPI property evidence CSV',props.to_csv(index=False),'epi_property_evidence.csv','text/csv',key='ep_epi_props_csv')
    if tox.empty:
        st.warning('EPI returned no usable ECOSAR organic-class predictions. Inspect the source output; no local fallback is applied.')
    else:
        st.warning('ECOSAR values are predictions. Retain solubility, domain and model alerts; do not average classes or treat them as measured data. Green algae predictions are not cyanobacteria-specific results.')
        st.session_state['ep_epi_toxicity']=tox
        classes=st.multiselect('ECOSAR classes to display',list(dict.fromkeys(tox['ECOSAR class'])),default=list(dict.fromkeys(tox['ECOSAR class'])),key='ep_epi_classes')
        acute=st.checkbox('Show LC50/EC50 only (hide ChV)',True,key='ep_epi_acute')
        shown=tox[tox['ECOSAR class'].isin(classes)]
        if acute:shown=shown[shown.Endpoint.str.upper().isin(['LC50','EC50'])]
        front=['Compound','ECOSAR class','Organism','Duration','Endpoint','Concentration (mg/L)','Max log Kow','Warnings','EPI selected log Kow','EPI selected solubility (mg/L)']
        st.dataframe(shown[front],hide_index=True,use_container_width=True,
                     column_config={'Concentration (mg/L)':st.column_config.NumberColumn(format='%.4g')})
        colmap=colours(classes,'ep_epi')
        fish=shown[(shown.Organism=='Fish') & (shown.Duration=='96-hr') & (shown.Endpoint.str.upper()=='LC50')]
        fig=go.Figure()
        for name in classes:
            d=fish[fish['ECOSAR class']==name]
            if len(d):fig.add_bar(x=d.Compound.map(labels),y=d['Concentration (mg/L)'],name=name,marker_color=colmap[name],text=d['Concentration (mg/L)'].map(lambda v:f'{v:.2f}'),textposition='outside',customdata=d[['Warnings']].to_numpy(),hovertemplate='%{x}<br>%{y:.4g} mg/L<br>%{customdata[0]}<extra>%{fullData.name}</extra>')
        fig.update_layout(title='ECOSAR fish 96-hour LC50 · separate chemical classes',barmode='group',xaxis_title='Compound',yaxis_title='Predicted LC50 (mg/L)')
        fig.update_yaxes(type='log',tickformat='.3g')
        show_fig(fig,key='ep_epi_fish_fig')
        st.download_button('Download all ECOSAR endpoints and references',tox.to_csv(index=False),'ecosar_predictions.csv','text/csv',key='ep_epi_tox_csv')
    st.download_button('Save full EPI evidence for offline reuse (JSON)',json.dumps(records,indent=2,ensure_ascii=False),'epi_evidence.json','application/json',key='ep_epi_json')

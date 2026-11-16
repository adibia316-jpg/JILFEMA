"""Resources inside the existing suspect-list and spectral-library managers."""

import streamlit as st
from jilfema import online
from jilfema.ms import sources
from jilfema.platform import IS_BROWSER


def panel(key, download_susdat=True):
    with st.expander("NORMAN, MassBank and other MS resources"):
        st.dataframe(
            sources.directory(), hide_index=True, column_config={"URL": st.column_config.LinkColumn()}
        )
        st.caption(
            "Use compound tables in the suspect/compound database importer, and actual spectra in the MSP/MGF/MassBank library importer. "
            "A formula or suspect-list match is not a confirmed spectral identity. Retain provider accessions, list versions, licences and references."
        )
        if not download_susdat:
            st.caption(
                "For versioned SusDat download, open the compound-database manager in Peak explorer or Non-target screening. "
                "Existing MassBank online lookup is under Find compounds online / fragment suggestions; downloaded libraries are searched offline."
            )
            return
        record = st.text_input(
            "NORMAN SusDat Zenodo release ID",
            "15741861",
            key=key + "_record",
            help="Start from the NORMAN S0 SusDat release. If Zenodo advertises an explicit newer API record, its metadata are shown for review.",
        )
        if st.button("Check SusDat release metadata", disabled=not online.enabled(), key=key + "_metadata"):
            try:
                st.session_state[key + "_release"] = sources.norman_release(record)
            except Exception as exc:
                st.error(f"SusDat metadata: {exc}")
        release = st.session_state.get(key + "_release")
        if not release:
            return
        st.json({k: v for k, v in release.items() if k != "Files"})
        files = release["Files"]
        selected = st.selectbox(
            "SusDat source file",
            range(len(files)),
            format_func=lambda i: files[i]["Name"] + " · " + f"{files[i]['Bytes'] / 1e6:.1f} MB",
            key=key + "_file",
        )
        st.caption(
            "Downloads can be large. Source URL, version, licence and checksum are retained. Predicted RTI is not imported as measured RT; PNECs do not become EC50 values."
        )
        name = st.text_input("Local database name", "NORMAN SusDat", key=key + "_name")
        checked = st.checkbox(
            "I reviewed the source version/licence and want to download and import this table",
            key=key + "_checked",
        )
        if IS_BROWSER:
            st.info(
                "Large direct-download import is available in the desktop Python app. Download in your browser and use the compound-table importer on supported tablet setups."
            )
        if st.button(
            "Download and import reviewed SusDat table",
            disabled=IS_BROWSER or not online.enabled() or not checked,
            key=key + "_install",
        ):
            try:
                with st.spinner("Downloading, verifying provider checksum and importing SusDat…"):
                    count = sources.install_norman(release, files[selected], name)
                st.success(
                    f"{count:,} compounds installed as {name}. Available offline to suspect screening, annotation and compound lookup."
                )
            except Exception as exc:
                st.error(f"SusDat import: {exc}")

"""Shared desktop upload limits (Streamlit sizes are configured in MiB)."""
MAX_UPLOAD_MB = 30 * 1024
MAX_UPLOAD_BYTES = MAX_UPLOAD_MB * 1024 * 1024
UPLOAD_CHUNK_BYTES = 8 * 1024 * 1024

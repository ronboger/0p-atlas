FROM python:3.12-slim AS builder
RUN apt-get update && apt-get install -y --no-install-recommends build-essential && rm -rf /var/lib/apt/lists/*
WORKDIR /app
COPY tools/fast_star_msa.c tools/fast_ca_feat.c tools/fast_superpose.c tools/build_pdb_titles.cpp ./tools/
RUN mkdir bin && gcc -O3 -fPIC -shared -o bin/libfast_star_msa.so tools/fast_star_msa.c -lm && \
    gcc -O3 -fPIC -shared -ffp-contract=off -o bin/libfast_ca_feat.so tools/fast_ca_feat.c -lm && \
    gcc -O3 -fPIC -shared -o bin/libfast_superpose.so tools/fast_superpose.c -lm && \
    g++ -O3 -std=c++17 -pthread -o bin/scan_pdb_titles tools/build_pdb_titles.cpp && \
    pip wheel --no-cache-dir --no-deps --wheel-dir /wheels \
      https://github.com/qiyunzhu/bmel/archive/c6e7dae03df78af9085b13cc8e46aa995d0fa2383d3465528c7f5ff89b1c3e28.tar.gz

FROM python:3.12-slim
RUN apt-get update && apt-get install -y --no-install-recommends libgomp1 && rm -rf /var/lib/apt/lists/*
WORKDIR /app
COPY requirements.txt ./
COPY --from=builder /wheels /wheels
RUN pip install --no-cache-dir -r requirements.txt /wheels/*.whl && rm -rf /wheels && \
    useradd --create-home --uid 10001 atlas && mkdir -p /var/cache/0p-atlas && chown atlas:atlas /var/cache/0p-atlas
COPY server.py phylo_store.py atlas_export_reader.py meta_index.py graph_metrics.py DESIGN_ADVICE.md ./
COPY static/ ./static/
COPY data/ ./data/
COPY --from=builder /app/bin/ ./bin/
ENV AFDB_ROOT=/data/atlas AFDB_ATLAS_DIR=/data/atlas/atlas_data \
    AFDB_META=/data/atlas/db/afdb_cluster_2m_0p_careflect.meta \
    AFDB_PLDDT=/data/atlas/db/afdb_cluster_2m_0p_careflect.plddt_stats.f32 \
    AFDB_CA_DB=/data/atlas/db/afdb_cluster_2m_0p_careflect \
    AFDB_PHYLO_DIR=/data/atlas/phylo AFDB_TAXONOMY_NPZ=/data/atlas/meta/afdb_2m_taxonomy.npz \
    AFDB_TAXDUMP_DIR=/data/atlas/taxdump AFDB_CACHE_DIR=/var/cache/0p-atlas \
    AFDB_META_SQLITE=/var/cache/0p-atlas/protein_meta.sqlite \
    ATLAS_MMAP=1 MALLOC_ARENA_MAX=2
USER atlas
EXPOSE 8095
HEALTHCHECK --interval=30s --timeout=10s --start-period=120s --retries=3 CMD python3 -c "import urllib.request,urllib.error; u='http://127.0.0.1:8095/api/stats?compact=1'; exec('try:\n r=urllib.request.urlopen(u,timeout=8); assert r.status == 200\nexcept urllib.error.HTTPError as e:\n assert e.code == 401')"
CMD ["python3", "server.py", "--host", "0.0.0.0", "--port", "8095"]

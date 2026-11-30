# ============================================================================
# 快速搭建（可选）
#   docker build -t gc-cnv:v0.1 .
#   docker run --rm -v /your/data:/data -v $PWD/outputs:/app/outputs gc-cnv:v0.1 \
#     ./run_all.sh --pairs /data/pairs.tsv --out /app/outputs
#
# 注意：容器内只有代码与资源，不含任何数据。
# ============================================================================
FROM continuumio/miniconda3:latest

WORKDIR /app

# 依赖（用 conda-forge + bioconda）
COPY environment.yml /tmp/environment.yml
RUN conda env create -f /tmp/environment.yml && \
    conda clean -afy

# 让 run_all.sh 默认用环境里的 python
ENV PATH=/opt/conda/envs/gc_cnv/bin:$PATH
ENV PYTHON=/opt/conda/envs/gc_cnv/bin/python3

COPY . /app

RUN chmod +x /app/run_all.sh /app/A_normalize/count_reads.sh \
             /app/C_purity/extract_baf.sh /app/setup.sh

# 自检（不通过会让 build 失败）
RUN /app/setup.sh

ENTRYPOINT ["/bin/bash"]

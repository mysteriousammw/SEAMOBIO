# SEAMOBIO lab image. Tools come from an exact, checksummed package list (seamobio-env-lock.txt),
# so the same versions are installed every time the image is built.
FROM mambaorg/micromamba:2.0.5
USER root
COPY docker/seamobio-env-lock.txt /tmp/lock.txt
RUN micromamba create -y -n seamobio --file /tmp/lock.txt && micromamba clean -a -y && rm /tmp/lock.txt
ENV PATH=/opt/conda/envs/seamobio/bin:$PATH
RUN useradd --system --uid 10001 --create-home seamobio && mkdir -p /app /data && chown seamobio /data
COPY app/seamobio_web.py app/seamobio_engine.py app/seamobio_sanger.py /app/
USER seamobio
WORKDIR /app
ENV SEAMOBIO_DATA=/data SEAMOBIO_HOST=0.0.0.0 SEAMOBIO_PORT=8000
EXPOSE 8000
HEALTHCHECK --interval=30s --timeout=5s CMD python -c "import urllib.request;urllib.request.urlopen('http://localhost:8000/healthz',timeout=3)"
ENTRYPOINT []
CMD ["python", "/app/seamobio_web.py"]

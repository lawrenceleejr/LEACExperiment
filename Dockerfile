FROM python:3.12-slim

WORKDIR /work
ENV MPLCONFIGDIR=/tmp/mpl

COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt

COPY . .

RUN useradd -m runner && chown -R runner /work
USER runner

ENV IN_CONTAINER=1
ENTRYPOINT ["./run.sh"]
CMD ["all"]

# Team 4, Rio Quantum Hack 2026, Challenge 2: the whole workflow in a container (Python 3.11, Qiskit and Ket).
#
#   docker build -t cras-team4 .
#   docker run --rm cras-team4                                    # python main.py: small tier, Qiskit
#   docker run --rm cras-team4 python main.py --tier medium --sdk ket
#   docker run --rm -v "$PWD/data:/app/data" -v "$PWD/results:/app/results" -v "$PWD/figures:/app/figures" \
#       cras-team4 python main.py                                 # with the challenge data (maps) and outputs kept
#   docker run --rm -p 8888:8888 cras-team4 jupyter lab --ip 0.0.0.0 --no-browser --allow-root   # demo.ipynb
#
# data/ (the organisers' data, not versioned) is not copied into the image: mount it as above.
FROM python:3.11-slim

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PIP_NO_CACHE_DIR=1 \
    MPLBACKEND=Agg

WORKDIR /app

COPY requirements.txt .
RUN pip install -r requirements.txt

COPY . .

CMD ["python", "main.py"]

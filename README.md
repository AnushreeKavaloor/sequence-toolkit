# Sequence Toolkit

A lightweight educational DNA sequence analysis web app.

## Features
- Parse multi-record FASTA input and validate DNA/IUPAC symbols
- Calculate sequence length, nucleotide counts and GC percentage
- Find simple ORFs across forward and reverse-complement strands
- Calculate reverse complement and translate DNA to protein
- Compare equal-length reference and variant sequences for SNPs
- Fetch nucleotide FASTA records from NCBI using accession IDs
- Save recent analysis history in Neon PostgreSQL

## Stack
- Frontend: HTML, CSS and vanilla JavaScript
- API: FastAPI on Vercel Python Functions
- Database: Neon PostgreSQL

## Environment
Set `DATABASE_URL` to your Neon PostgreSQL connection string in Vercel Project Settings. Never commit database credentials.

## Local development
Install dependencies with `pip install -r requirements.txt`, then run `uvicorn api.index:app --reload`. Serve `index.html` from the project root using a static server and proxy `/api/*` to port 8000.

## Notes
This tool is for learning and research demonstrations, not medical diagnosis. NCBI fetch requires an internet connection.

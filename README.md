# Integrating Metadata Standards & Knowledge Graphs into openBIS

## Overview

This project provides an automated pipeline for transforming experimental metadata from openBIS into a semantically enriched knowledge graph.  
The system retrieves metadata directly from openBIS, annotates metadata terms using ontology services, generates SDRF and RO-Crate metadata representations, converts the data into RDF, and imports the resulting graph into Neo4j.

The overall goal of the project is to improve metadata interoperability, semantic integration, and FAIR data management for omics and bioinformatics workflows.

## Features

- Automated metadata extraction from openBIS
- Integration into openBIS via button plugin
- Ontology annotation using OLS
- SDRF generation
- RO-Crate generation
- Import of RDF data into Neo4j
- Knowledge graph creation and exploration
- FastAPI-based REST API
- Docker-based deployment

## Workflow Overview

The pipeline consists of the following steps:

1. User triggers the export via the openBIS button plugin
2. Metadata is retrieved from openBIS
3. Metadata terms are annotated using ontology services (OLS)
4. SDRF files are generated
5. RO-Crates are generated
6. The generated RO-Crate, including SDRF metadata, is compressed into a ZIP archive
7. The ZIP archive is returned via the API response and downloaded through the browser
8. RDF data is imported into Neo4j
9. The resulting knowledge graph can be queried and explored

## Components

### openBIS Button Plugin

#### `docker_volume_files/plugin.js`

The workflow is initiated directly from openBIS via a custom button plugin.

The plugin:

- Sends an HTTP request to the FastAPI backend
- Transfers the selected MSA identifier
- Passes authentication and project information
- Triggers the metadata export pipeline automatically

### FastAPI Backend

#### `openbis_compose_local/fastapi/main.py`

The FastAPI application serves as the central API layer of the project.

Responsibilities:

- Receiving export requests
- Orchestrating the workflow
- Handling metadata processing
- Generating SDRF and RO-Crates
- Returning the generated RO-Crate ZIP file (+ SDRF) to the client
- Starting RDF import into Neo4j

### Ontology Annotation

#### `openbis_compose_local/fastapi/exporter.py`

Metadata terms are annotated using the Ontology Lookup Service (OLS).

The annotation step:

- Normalizes metadata terms
- Maps free-text terms to ontology concepts
- Improves semantic interoperability

### SDRF Generation

#### `openbis_compose_local/fastapi/exporter.py`

The pipeline automatically generates SDRF (Sample and Data Relationship Format) files from openBIS metadata.

The SDRF representation:

- Standardizes sample and MSA metadata
- Captures relationships between MSA, samples and data files
- Improves reproducibility

### RO-Crate Generation

#### `openbis_compose_local/fastapi/exporter.py`

RO-Crates are generated to package:

- Metadata
- Experimental context
- Associated files
- Semantic annotations

The generated RO-Crates provide FAIR-compliant metadata packaging.

### Neo4j Integration

#### `openbis_compose_local/fastapi/importer.py`

The generated RDF data is imported into Neo4j using the neosemantics (n10s) plugin.

The importer is responsible for:

- Establishing the connection to the Neo4j database
- Initializing the RDF configuration
- Creating required uniqueness constraints
- Importing RDF data into the graph database
- Creating relationships between metadata entities

The RDF graph contains semantic relationships between:

- samples
- proteins
- MSAs
- abundances

This enables graph-based exploration and querying of interconnected metadata.

#### Accessing Neo4j

Neo4j Browser:
`http://localhost:7474`

## Installation

### Prerequisites

Required software:

- Docker
- Docker Compose
- Python 3.12
- Neo4j

### Clone Repository

`git clone <repository-url>`

### Docker Setup

The project is intended to run inside the existing `openbis_compose_local` environment.

Navigate to:
`openbis_compose_local/`

Start all services:
`docker-compose up -d --build`

This starts:

- openBIS
- Neo4j
- FastAPI backend

The required Python packages are installed automatically inside the Docker environment.
`openbis_compose_local/fastapi/requirements.txt`

Installed packages include:

- fastapi
- uvicorn
- pybis
- pandas
- rocrate
- requests
- neo4j>=5.0

Additional dependencies and utilities include:

- nodejs
- npm
- rochtml
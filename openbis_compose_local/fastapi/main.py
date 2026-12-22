from fastapi import FastAPI, Request, BackgroundTasks
from fastapi.responses import FileResponse
from exporter import create_rocrate
from fastapi.middleware.cors import CORSMiddleware
import os
from importer import import_rocrate

# Create FastAPI application instance
app = FastAPI()

# # Add CORS middleware to allow requests from any origin
app.add_middleware(
    CORSMiddleware,
    allow_origins=["*"],
    allow_credentials=True,
    allow_methods=["*"],
    allow_headers=["*"],
)

# FastAPI endpoint to export a RO-Crate and start import
@app.get("/api/export/{msa_id}")
def export(msa_id: str, request: Request, space: str, project: str, background_tasks: BackgroundTasks):
    
    # Extract authorization token from request headers
    token = request.headers.get("Authorization")

    # Call exporter function to generate RO-Crate. Returns: metadata_path (path to JSON-LD file (for Neo4j import)) & zip_path (path to zipped RO-Crate (for download))
    metadata_path, zip_path, protein_path = create_rocrate(msa_id, token, space=space, project=project)

    # Start Neo4j import asynchronously in the background
    background_tasks.add_task(import_rocrate, metadata_path, protein_path)

    # Schedule deletion of the ZIP file after response is sent
    background_tasks.add_task(os.remove, zip_path)

    # Return the generated RO-Crate ZIP file to the client
    return FileResponse(
        zip_path,
        media_type="application/zip",
        filename=f"rocrate_{msa_id}.zip"
    )
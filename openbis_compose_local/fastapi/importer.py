#!/usr/bin/env python3
from __future__ import annotations

import os
import time
from pathlib import Path
from neo4j import GraphDatabase
from neo4j.exceptions import ServiceUnavailable, Neo4jError
from urllib.parse import quote
import logging
import pandas as pd

# Logging info
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s | %(levelname)s | %(message)s",
    force=True
)

logger = logging.getLogger(__name__)

# Read Neo4j connection settings from environment variables
NEO4J_URI = os.getenv("NEO4J_URI", "bolt://neo4j:7687")
NEO4J_USER = os.getenv("NEO4J_USER", "neo4j")
NEO4J_PASSWORD = os.getenv("NEO4J_PASSWORD", "testpassword")

# After importing, delete everything except sample, MSA & proteins
PRUNE_TO_DOMAIN = os.getenv("PRUNE_TO_DOMAIN", "true").lower() in {"1", "true", "yes"}

# Labels from import (MSA, Sample, Protein)
SAMPLE_LABEL = os.getenv("SAMPLE_LABEL", "ns0__Sample")
MSA_LABEL = os.getenv("MSA_LABEL", "ns0__MassSpectrometryAnalysis")
PROTEIN_LABEL = os.getenv("PROTEIN_LABEL", "Protein")
ABUNDANCE_LABEL = os.getenv("ABUNDANCE_LABEL", "Abundance")

# Wait until Neo4j responds to Bolt
def wait_for_neo4j(driver, timeout_s: int = 120) -> None:
    deadline = time.time() + timeout_s
    last_err = None

    while time.time() < deadline:
        try:
            with driver.session() as session:
                session.run("RETURN 1").consume()
            return
        except (ServiceUnavailable, Neo4jError) as e:
            last_err = e
            time.sleep(2)

    raise RuntimeError(f"Neo4j could not be reached in time. Last error: {last_err}")

def run_cypher(driver, cypher: str, **params):
    with driver.session() as session:
        result = session.run(cypher, **params)
        return [record.data() for record in result]

# Main function to import a RO-Crate JSON-LD file & protein table into Neo4j
def import_rocrate(file_path: str, protein_path: str = None) -> None:

    # Extract and URL-encode file name (important for Neo4j file:// URIs)
    file_name = os.path.basename(file_path)
    file_name = quote(file_name)

    # Construct Neo4j import path (must match mounted import directory)
    import_uri = f"file:///var/lib/neo4j/import/{file_name}"

    logger.info(f"Importing file: {file_name}")

    # Create Neo4j driver instance
    driver = GraphDatabase.driver(NEO4J_URI, auth=(NEO4J_USER, NEO4J_PASSWORD))
    try:
        # Wait until Neo4j is ready to accept connections
        wait_for_neo4j(driver)

        # Cleanup: Remove previous import of the same file
        with driver.session() as session:
            res = session.run(
                """
                MATCH (n)
                WHERE n.import_file = $file
                RETURN count(n) AS cnt
                """,
                file=file_name
            ).single()

            cnt = res["cnt"]

            if cnt > 0:
                session.run(
                    """
                    MATCH (n)
                    WHERE n.import_file = $file
                    DETACH DELETE n
                    """,
                    file=file_name
                )
                logger.info(f"Old import removed ({cnt} nodes) for {file_name}")


        # Ensure uniqueness constraint for RDF resources (required by n10s)
        try:
            run_cypher(
                driver,
                """
                CREATE CONSTRAINT n10s_unique_uri IF NOT EXISTS
                FOR (r:Resource)
                REQUIRE r.uri IS UNIQUE
                """
            )
        except Neo4jError:
            # Ignore if constraint already exists
            pass

        # Initialize n10s (Neosemantics) graph configuration
        try:
            run_cypher(driver, """
            CALL n10s.graphconfig.init({
            handleVocabUris: "SHORTEN",
            handleMultival: "OVERWRITE",    // strings instead of arrays
            keepLangTag: false,
            keepCustomDataTypes: true,
            applyNeo4jNamingStrategy: true
            })
            """)
            logger.info("GraphConfig initialised.")
        except Exception as e:
            # Configuration already exists
            logger.info("GraphConfig already exists; skip initialisation.")   

        # Import JSON-LD file using n10s
        run_cypher(
            driver,
            """
            CALL n10s.rdf.import.fetch($uri, "JSON-LD")
            YIELD terminationStatus, triplesParsed, triplesLoaded, namespaces, extraInfo
            RETURN terminationStatus, triplesParsed, triplesLoaded, namespaces, extraInfo
            """,
            uri=import_uri,
        )

        logger.info("Import completed.")

        # Rename property keys
        property_rename = {

            # Sample
            "ns4__organism":  "Organism",
            "ns5__EFO_0000635": "Organism_part",
            "ns5__EFO_0000324": "Cell_type",
            "ns2__CLO_0000031": "Cell_line",
            "ns3__sex": "Sex",
            "ns5__EFO_0000399": "Developmental_stage",
            "ns1__D004194": "Disease",
            "ns5__EFO_0000246": "Age",
            "ns2__MS_1000003": "Sample_status",
            "http://schema.org/Barcode": "Custom_barcode",

            # general metadata
            "sch__name": "Name",
            "sch__identifier": "Identifier",
            "sch__description": "Description",
            "ns2__PRIDE_0000705": "Storage_conditions",
            "ns2__PRIDE_0000709": "Collection",
            "ns2__OPMI_0000302": "Registration_date",
            "ns2__NCIT_C61419": "Group_code",
            "ns2__NCIT_C165057": "Project_code",
            "sch__owner": "Owner",
            "ns2__NCIT_C93644": "Date_of_receipt",
            "ns2__NCIT_C164337": "Patient_ID",
            "ns5__EFO_0004095": "Data_file",
            "ns6__notes": "Notes",
            "ns6__AFR_0002017": "Comments",
            "ns2__MS_1000831": "SOP_experimental_goals",
            "ns2__NCIT_C68616": "Start_date",
            "ns2__NCIT_C68617": "End_date",
            "ns2__MS_1003083": "Raw_data_file_location",
            "ns2__MS_1003084": "Processed_data_file_location",

            # proteomics
            "ns2__MS_1000463": "Instrument",
            "ns2__PRIDE_0000549": "MS2_analyzer_type",
            "ns2__MS_1001044": "Cleavage_agent_details",
            "rdfs__label": "Label",
            "ns2__NCIT_C161784": "Data_acquisition_method",
            "ns2__PRIDE_0000576": "Fragment_mass_tolerance",
            "ns2__PRIDE_0000575": "Precursor_mass_tolerance",
            "ns2__PRIDE_0000479": "MS1_scan_range",
            "ns2__PRIDE_0000550": "Fractionation_method",
            "ns2__NCIT_C48036": "Operator",
            "ns2__MS_1001055": "Modification_parameters"
        }    

        for old, new in property_rename.items():
            run_cypher(driver, f"""
            MATCH (n)
            WHERE n.`{old}` IS NOT NULL
            SET n.{new} = n.`{old}`
            REMOVE n.`{old}`
            """)        

        # Import protein table (tsv)
        if protein_path:

            protein_file_name = os.path.basename(protein_path)
            protein_file_path = f"/var/lib/neo4j/import/{protein_file_name}"

            logger.info(f"Importing protein table via pandas: {protein_file_name}")

            # Load TSV into DataFrame
            df = pd.read_csv(protein_file_path, sep="\t")

            logger.info(f"Loaded {len(df)} protein rows")

            sample_cols = [c for c in df.columns if c.startswith("/")]

            logger.info(f"Sample columns in protein table: {sample_cols}")

            # Convert to list of dicts (Neo4j-friendly)
            records = df.to_dict("records")

            # Batch import using UNWIND
            run_cypher(driver, """
            UNWIND $rows AS row

            MERGE (p:Protein {Id: row.Protein_ID})
            SET p.Name = row.Protein_Name,
                p.Genes = row.Genes,
                p.Description = row.Protein_Description,
                p.Sequence = row.Protein_Sequence

            WITH p, row, $sample_cols AS cols
            UNWIND cols AS col

            WITH p, row, col, toFloat(row[col]) AS value
            WHERE value IS NOT NULL AND value <> 0 AND NOT isNaN(value)

            MATCH (s:ns0__Sample)
            WHERE col = s.Identifier

            MATCH (msa:ns0__MassSpectrometryAnalysis)
            WHERE (s)-[:sch__hasPart]->(msa)

            MERGE (m:Abundance {
                Sample_id: s.Identifier,
                Protein_id: p.Id,
                MSA_id: msa.Identifier
            })

            MERGE (s)-[:measured]->(m)
            MERGE (msa)-[:measured]->(m)
            MERGE (m)-[:identified]->(p)

            SET m.Abundance = value

            // Remove old RDF relationship
            WITH DISTINCT s, msa
            MATCH (s)-[old:sch__hasPart]->(msa)
            DELETE old
            """,
            rows=records,
            sample_cols=sample_cols
            )

            logger.info("Protein table import (DataFrame) completed.")

        # Tag imported nodes with file identifier
        run_cypher(
            driver,
            """
            MATCH (n)
            WHERE n:Resource OR n.uri IS NOT NULL
            SET n.import_file = $file
            """,
            file=file_name
        )        

        # Pruning: keep only domain-specific nodes
        if PRUNE_TO_DOMAIN:
            # Delete all nodes that are not sample, MSA or protein
            run_cypher(
                driver,
                f"""
                MATCH (n)
                WHERE NOT (n:`{SAMPLE_LABEL}` OR n:`{MSA_LABEL}` OR n:`{PROTEIN_LABEL}` OR n:`{ABUNDANCE_LABEL}`)
                DETACH DELETE n
                """
            )

            # Remove generic :Resource label from remaining nodes
            run_cypher(
                driver,
                f"""
                MATCH (n)
                WHERE n:`{SAMPLE_LABEL}` OR n:`{MSA_LABEL}` OR n:`{PROTEIN_LABEL}` OR n:`{ABUNDANCE_LABEL}`
                REMOVE n:Resource
                """
            )

            logger.info("Graph reduced to samples, MSA, proteins & abundances.")

        # Register this import run
        run_cypher(
            driver,
            """
            MERGE (i:ImportRun {file: $file})
            SET i.timestamp = datetime()
            """,
            file=file_name
        )            

        logger.info("ImportRun registered")

    finally:
        # Always close the Neo4j connection
        driver.close()
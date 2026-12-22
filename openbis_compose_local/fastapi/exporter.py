from pybis import Openbis
import pandas as pd
import re
from rocrate.rocrate import ROCrate
from pathlib import Path
from rocrate.model.contextentity import ContextEntity
import requests
from urllib.parse import quote
import datetime
import subprocess
import tempfile
import shutil
import logging

# OpenBIS connection
def get_openbis(token=None):
    # Connect to openBIS instance (SSL verification disabled for local setup)
    o = Openbis("https://localhost", verify_certificates=False)
    # Use session token for authentication
    o.set_token(token)
    return o

### Main export funktion ###

## Read MS metadata along with the corresponding sample metadata from openBIS and save it to a DataFrame ##
# Retrieve MS-Analysis Objects
def create_rocrate(msa_id: str, token=None, space: str = None, project: str = None):
    # Ensure required parameters are provided
    if not space or not project:
        raise ValueError("space and project must be specified")    
    
    # Connect to openBIS
    o = get_openbis(token)

    # Retrieve MS analysis object
    obj = o.get_object(msa_id)
    objects = [obj]

    # Collect all rows for DataFrame
    all_rows = []

    # Map property codes to labels
    property_label_map = {
        pt.code.lower(): pt.label.replace(" ", "_")
        for pt in o.get_property_types()
    }

    # Convert property code to label with prefix
    def get_label(code, prefix):
        code_lower = code.lower()
        label = property_label_map.get(code_lower)
        if label:
            return f"{prefix}_{label}"
        else:
            return f"{prefix}_{code}"

    # Controlled vocabulary lookup
    vocabulary_map = {}

    for pt in o.get_property_types():
        if pt.dataType == "CONTROLLEDVOCABULARY" and pt.vocabulary:
            vocab_code = pt.vocabulary  

            # Retrieve all term codes for this vocabulary
            term_codes = o.get_terms(vocabulary=vocab_code).df['code'].tolist()

            for code in term_codes:
                term = o.get_term(vocabularyCode=vocab_code, code=code)
                vocabulary_map[(term.code)] = term.label

    # Replace controlled vocabulary codes with labels
    def get_value(value):
        if value is None:
            return None
        value = value.strip()
        return vocabulary_map.get(value, value)

    # Extract MS + Sample + SOP metadata
    for obj in objects:

        # # Basic MSA metadata
        obj_info = {
            'msa_PermId': obj.permId,
            'msa_Identifier': obj.identifier,
            'msa_Type': obj.type,
            'msa_Registration_Date': obj.registrationDate
        }

        # Property Codes and Values
        props_dict = obj.props.all()
        props_dict_labeled = {}

        # Convert property codes and values
        for code, value in props_dict.items():
            if code.lower() == "msa.mapping":   # # Skip unwanted property
                continue

            label = get_label(code, "msa")
            clean_value = get_value(value)
            props_dict_labeled[label] = clean_value

        # Combine MSA metadata and Properties
        combined_dict = {**obj_info, **props_dict_labeled}

        # Get linked samples (parents)
        parents = obj.get_parents(type='SAMPLE')

        for parent in parents:

            # Sample metadata
            sample_info = {
                'sample_PermId': parent.permId,
                'sample_Identifier': parent.identifier,
                'sample_Type': parent.type,
                'sample_Collection': parent.collection,
                'sample_Registration_Date': parent.registrationDate
            }

            # Sample Properties
            sample_props = parent.props.all()

            sample_props_labeled = {}

            for code, value in sample_props.items():
                label = get_label(code, "sample")
                clean_value = get_value(value)
                sample_props_labeled[label] = clean_value

            # Find SOP parent metadata
            sop_info = {}

            sample_parents = parent.get_parents()

            for sop in sample_parents:

                sop_props = sop.props.all()
                name_value = sop_props.get('$name')

                if name_value and 'SOP' in name_value:

                    sop_prop_types = sop.props.types or {}

                    prop_code = 'experimental_step.experimental_goals'

                    label = sop_prop_types[prop_code].label if prop_code in sop_prop_types else 'experimental_goals'

                    sop_info = {
                        f'sop_{label}': sop_props.get(prop_code)
                    }

            # Combine all metadata
            row = {**combined_dict, **sample_info, **sample_props_labeled, **sop_info}
            all_rows.append(row)


    # Create DataFrame
    final_df = pd.DataFrame(all_rows)

    # Remove HTML tags from text fields
    def remove_html_tags(text):
        if isinstance(text, str):
            return re.sub(r"<.*?>", "", text)
        return text


    for col in final_df.columns:
        final_df[col] = final_df[col].apply(remove_html_tags)

    ## Ontology Mapping (OLS) ##
    # Cache (prevents duplicate API calls)
    ontology_cache = {}

    def ols_search(term, ontology):
        key = (term, ontology)
        if key in ontology_cache:
            return ontology_cache[key]

        try:
            url = f"https://www.ebi.ac.uk/ols4/api/search"

            params = {
                "q": term,
                "ontology": ontology,
                "type": "class",
                "rows": 5
            }

            r = requests.get(url, params=params, timeout=10)

            if r.status_code != 200:
                raise Exception(f"OLS HTTP {r.status_code}")

            data = r.json()
            results = data.get("response", {}).get("docs", [])

            if not results:
                raise Exception("No OLS results")

            best = results[0]

            label = best.get("label")
            iri = best.get("iri")
    
            if not label or not iri:
                raise Exception("Missing label/iri")

            obo_id = iri.split("/")[-1].replace("_", ":")

            result = f"{label} ({obo_id})"
            ontology_cache[key] = result

            return ontology_cache[key]

        except Exception as e:
            logging.warning(f"OLS lookup failed for {term}: {e}")

        ontology_cache[key] = (term, None)
        return ontology_cache[key]


    def map_term(term, ontology):
        return ols_search(term, ontology)


    def map_column(df, column, ontology):
        unique_values = df[column].dropna().unique()

        mapping = {}

        for v in unique_values:
            mapped = map_term(v, ontology)

            label = mapped
            obo_id = None

            if mapped and "(" in mapped:
                label = mapped.split(" (")[0]
                obo_id = mapped.split("(")[-1].replace(")", "")

            if label and obo_id:
                combined = f"{label} ({obo_id})"
            else:
                combined = label

            mapping[v] = combined

        df[f"{column}_mapped"] = df[column].map(mapping)
        return df


    # Columns -> Ontology
    column_ontologies = {
        "msa_MS2_analyzer_type": "ms",
        "sample_Organism_part": "uberon",
        "sample_Organism": "ncbitaxon",
        "sample_Custom_organism": "ncbitaxon",
        "msa_Data_Acquisition_Method": "pride" ,
        "msa_Instrument": "ms",
        "msa_Cleavage_agent_details": "ms",
        "msa_Label": "pride",
        "sample_Disease": "mondo",
        "sample_Sex": "pato",
        "sample_Cell_type": "cl",
        "sample_Sample_status": "ncit",
        "msa_Fractionation_method": "pride",
        "sample_Developmental_stage": "efo",
        # "msa_Modification_parameters": "unimod"
    }


    # Mapping
    mapped_df = final_df.copy()

    for column, ontology in column_ontologies.items():

        if column in mapped_df.columns:
            mapped_df = map_column(mapped_df, column, ontology)

    ## SDRF Export (MS-Proteomics & Human) ##
    sdrf_mapping = {
        'sample_PermId': 'source name',
        'sample_Patient_ID': 'characteristics[individual]',
        'organism': 'characteristics[organism]',
        'sample_Organism_part_mapped': 'characteristics[organism part]',
        'biological replicate': 'characteristics[biological replicate]',
        'sample_Disease_mapped': 'characteristics[disease]',
        'sample_Age': 'characteristics[age]',
        'sample_Sex_mapped': 'characteristics[sex]',
        'sample_Cell_type_mapped': 'characteristics[cell type]',
        'sample_Developmental_stage_mapped': 'characteristics[developmental stage]',
        'sample_Sample_status_mapped': 'characteristics[sample status]',
        'msa_PermId': 'assay name',
        'technology type': 'technology type',
        'technical replicate': 'comment[technical replicate]',
        'msa_Data_Acquisition_Method_mapped': 'comment[proteomics data acquisition method]',
        'msa_Instrument_mapped': 'comment[instrument]',
        'msa_Cleavage_agent_details': 'comment[cleavage agent details]',
        'msa_Label_mapped': 'comment[label]',
        'fraction identifier': 'comment[fraction identifier]',
        'msa_Precursor_mass_tolerance': 'comment[precursor mass tolerance]',
        'msa_Fragment_mass_tolerance': 'comment[fragment mass tolerance]',
        'msa_Modification_parameters': 'comment[modification parameters]',
        'msa_Fractionation_method_mapped': 'comment[fractination method]',
        'msa_MS2_analyzer_type_mapped': 'comment[ms2 analyzer type]',
        'msa_MS1_scan_range': 'comment[ms1 scan range]',
        'msa_Start_Date': 'comment[acquisition date]',
        'sop_experimental_goals': 'comment[sample preparation]',
        'sdrf version': 'comment[sdrf version]',
        'msa_Raw_Data_File_Location': 'comment[data file]'
    }

    # Change age format
    def format_age(x):
        if pd.isna(x):
            return x
        
        if isinstance(x, str):
            # Extract the number (e.g. from "40 years")
            match = re.search(r"\d+", x)
            if match:
                years = int(match.group())
                return f"{years}Y"
        
        return x

    # Removes OBO-style brackets (ID and scores)
    def remove_ontology_info(text):
        if isinstance(text, str):
            return re.sub(
                r"\s*\(([A-Za-z]+:[A-Za-z0-9_.:-]+)(,\s*[^)]+)?\)",
                "",
                text
            )
        return text    

    def create_sdrf(df, mapping):

        # Organism Fallback: Custom > Standard
        def choose_organism(row):
            custom = row.get('sample_Custom_organism_mapped')
            organism = row.get('sample_Organism_mapped')

            if pd.notna(custom) and str(custom).strip() != "":
                return custom
            return organism        

        df['organism'] = df.apply(choose_organism, axis=1)

        # Add the remaining missing columns from the mapping
        for col in mapping.keys():
            if col not in df.columns:
                df[col] = pd.NA        

        # Select only relevant columns
        sdrf_df = df[list(mapping.keys())].copy()
        
        # Rename columns
        sdrf_df.rename(columns=mapping, inplace=True)    

        # Apply to all columns
        for col in sdrf_df.columns:
            sdrf_df[col] = sdrf_df[col].apply(remove_ontology_info)        
        
        # Order as in the mapping
        sdrf_df = sdrf_df[list(mapping.values())]

        # Replace missing values
        sdrf_df = sdrf_df.replace(r'^\s*$', pd.NA, regex=True)  # empty strings -> NA
        sdrf_df = sdrf_df.fillna("not available")

        # Set technology type
        if 'technology type' in sdrf_df.columns:
            sdrf_df['technology type'] = "proteomic profiling by mass spectrometry"        

        # Set SDRF version
        if 'comment[sdrf version]' in sdrf_df.columns:
            sdrf_df['comment[sdrf version]'] = "v1.1.0"

        # Convert string columns to lower case
        str_cols = sdrf_df.select_dtypes(include="string").columns
        
        # Exclude columns
        exclude_cols = ['comment[data file]', 'source name', 'assay name', 'characteristics[individual]', 'comment[cleavage agent details]', 'comment[fragment mass tolerance]', 'comment[sample preparation]', 'characteristics[age]', 'comment[modification parameters]']
        
        for col in str_cols:
            if col not in exclude_cols:
                sdrf_df[col] = sdrf_df[col].str.lower()

        if 'characteristics[age]' in sdrf_df.columns:
            sdrf_df['characteristics[age]'] = sdrf_df['characteristics[age]'].apply(format_age)

        if 'comment[label]' in sdrf_df.columns:
            sdrf_df['comment[label]'] = sdrf_df['comment[label]'].apply(
                lambda x: "label free sample"
                if isinstance(x, str) and "label" in x.lower() and "free" in x.lower()
                else x
            )         

        return sdrf_df

    def save_sdrf(df, path):
        df.to_csv(path, sep="\t", index=False)

    crate_df = mapped_df.copy()

    for col in crate_df.columns:
        crate_df[col] = crate_df[col].apply(remove_ontology_info)

    ## Create RO-Crate ##
    crate = ROCrate()

    # Licence Entity
    license_entity = crate.add(ContextEntity(
        crate,
        "https://creativecommons.org/licenses/by/4.0/",
        properties={
            "@type": "CreativeWork",
            "name": "Creative Commons Attribution 4.0 International",
            "description": "This work is licensed under the Creative Commons Attribution 4.0 International License.",
            "identifier": "https://creativecommons.org/licenses/by/4.0/"
        }
    ))

    # Root metadata
    crate.root_dataset["name"] = f"openBIS export {project}"
    crate.root_dataset["description"] = "RO-Crate generated from openBIS metadata"
    crate.root_dataset["license"] = license_entity
    crate.root_dataset["datePublished"] = datetime.date.today().isoformat()

    # Property Definition
    sample_properties = [
        "Collection","Registration_Date","Group_Code","Project_Code","Owner",
        "Date_of_receipt","Custom_Barcode","Sample_status","Organism","Custom_organism",
        "Organism_part","Cell_type","Storage_Conditions","Patient_ID","Age","Sex",
        "Disease","Cell_line","Developmental_stage","Data_file","Notes",
        "Comments","sop_experimental_goals"
    ]

    msa_properties = [
        "Registration_Date","Group_Code","Project_Code","Start_Date",
        "End_Date","Operator","Data_Acquisition_Method",
        "Instrument","Fractionation_method","Cleavage_agent_details","MS2_analyzer_type",
        "Modification_parameters","Fragment_mass_tolerance","Label","Precursor_mass_tolerance",
        "MS1_scan_range","Raw_Data_File_Location","Processed_Data_File_Location","Comments"
    ]

    ontology_mapping = {

        # Sample
        "Organism": "http://purl.uniprot.org/core/organism",
        "Custom_organism": "http://purl.uniprot.org/core/organism",
        "Organism_part": "http://www.ebi.ac.uk/efo/EFO_0000635",
        "Cell_type": "http://www.ebi.ac.uk/efo/EFO_0000324",
        "Cell_line": "http://purl.obolibrary.org/obo/CLO_0000031",
        "Sex": "http://purl.org/ccf/sex",
        "Developmental_stage": "http://www.ebi.ac.uk/efo/EFO_0000399",
        "Disease": "http://id.nlm.nih.gov/mesh/D004194",
        "Age": "http://www.ebi.ac.uk/efo/EFO_0000246",
        "Sample_status": "http://purl.obolibrary.org/obo/MS_1000003",
        "Custom_Barcode": "http://schema.org/Barcode",

        # general metadata
        "Storage_Conditions": "http://purl.obolibrary.org/obo/PRIDE_0000705",
        "Collection": "http://purl.obolibrary.org/obo/PRIDE_0000709",
        "Registration_Date": "http://purl.obolibrary.org/obo/OPMI_0000302",
        "Group_Code": "http://purl.obolibrary.org/obo/NCIT_C61419",
        "Project_Code": "http://purl.obolibrary.org/obo/NCIT_C165057",
        "Owner": "http://schema.org/owner",
        "Date_of_receipt": "http://purl.obolibrary.org/obo/NCIT_C93644",
        "Patient_ID": "http://purl.obolibrary.org/obo/NCIT_C164337",
        "Data_file": "http://www.ebi.ac.uk/efo/EFO_0004095",
        "Notes": "http://www.geneontology.org/formats/oboInOwl#notes",
        "Comments": "http://purl.allotrope.org/ontologies/result#AFR_0002017",
        "sop_experimental_goals": "http://purl.obolibrary.org/obo/MS_1000831",
        "Start_Date": "http://purl.obolibrary.org/obo/NCIT_C68616",
        "End_Date": "http://purl.obolibrary.org/obo/NCIT_C68617",
        "Raw_Data_File_Location": "http://purl.obolibrary.org/obo/MS_1003083",
        "Processed_Data_File_Location": "http://purl.obolibrary.org/obo/MS_1003084",

        # proteomics
        "Instrument": "http://purl.obolibrary.org/obo/MS_1000463",
        "MS2_analyzer_type": "http://purl.obolibrary.org/obo/PRIDE_0000549",
        "Cleavage_agent_details": "http://purl.obolibrary.org/obo/MS_1001044",
        "Label": "http://www.w3.org/2000/01/rdf-schema#label",
        "Data_Acquisition_Method": "http://purl.obolibrary.org/obo/NCIT_C161784",
        "Fragment_mass_tolerance": "http://purl.obolibrary.org/obo/PRIDE_0000576",
        "Precursor_mass_tolerance": "http://purl.obolibrary.org/obo/PRIDE_0000575",
        "MS1_scan_range": "http://purl.obolibrary.org/obo/PRIDE_0000479",
        "Fractionation_method": "http://purl.obolibrary.org/obo/PRIDE_0000550",
        "Operator": "http://purl.obolibrary.org/obo/NCIT_C48036",
        "Modification_parameters": "http://purl.obolibrary.org/obo/MS_1001055"
    }    

    # Ontology Mapping
    ontology_map = {} 
    all_properties = list(set(sample_properties + msa_properties)) 

    for prop in all_properties:

        # Manual mapping
        if prop in ontology_mapping:
            ontology_map[prop] = ontology_mapping[prop]
        
    # Expand context automatically 
    extra_terms = {}

    for prop in sample_properties + msa_properties:
        if prop in ontology_map:
            extra_terms[prop] = ontology_map[prop]

    crate.metadata.extra_terms = extra_terms

    # Space Entity
    space_entity = crate.add(ContextEntity(
        crate,
        f"#space-{space}",
        properties={
            "@type": "Space",
            "name": space,
            "identifier": space
        }
    ))

    crate.root_dataset.append_to("hasPart", space_entity)

    # Projekt Entity
    project_entity = crate.add(ContextEntity(
        crate,
        f"#project-{project}",
        properties={
            "@type": "Project",
            "name": project,
            "identifier": project
        }
    ))

    # Add project to Space
    space_entity.append_to("hasPart", project_entity)

    def get_mapped_value(row, prefix, prop):
        # Priority: <prefix>_<prop>_mapped -> <prefix>_<prop> -> fallback: prop (if present without a prefix)
        mapped_col = f"{prefix}_{prop}_mapped"
        normal_col = f"{prefix}_{prop}"

        # Mapped takes priority
        if mapped_col in row and row[mapped_col] and str(row[mapped_col]) != "nan":
            return row[mapped_col]

        # Otherwise normal
        if normal_col in row and row[normal_col] and str(row[normal_col]) != "nan":
            return row[normal_col]

        # Fallback
        if prop in row and row[prop] and str(row[prop]) != "nan":
            return row[prop]

        return None

    sample_entities = {}

    for _, row in crate_df.iterrows():

        sample_id = f"#sample-{row['sample_PermId']}"
        msa_id = f"#msa-{row['msa_PermId']}"

        # Sample Entities
        if sample_id not in sample_entities:
            
            sample_props = {
                "@type": "Sample",
                "name": row["sample_Name"],
                "identifier": str(row["sample_Identifier"])
            }

            for prop in sample_properties:

                value = get_mapped_value(row, "sample", prop)

                if value:
                    sample_props[prop] = str(value)

            sample_entity = crate.add(ContextEntity(
                crate,
                sample_id,
                properties=sample_props
            ))

            sample_entities[sample_id] = sample_entity
            project_entity.append_to("hasPart", sample_entity)

        else:
            sample_entity = sample_entities[sample_id]

        # MS Entity
        msa_props = {
            "@type": "MassSpectrometryAnalysis",
            "name": row["msa_Name"],
            "identifier": str(row["msa_Identifier"]),
            "description": str(row["msa_Description"])
        }

        for prop in msa_properties:

            value = get_mapped_value(row, "msa", prop)

            if value:
                msa_props[prop] = str(value)

        msa_entity = crate.add(ContextEntity(
            crate,
            msa_id,
            properties=msa_props
        ))

        sample_entity.append_to("hasPart", msa_entity)

    # Export folder
    tmp_dir = tempfile.mkdtemp()
    export_dir = Path(tmp_dir)

    # Dataframe Export (CSV)
    csv_path = export_dir / "openbis_export.csv"
    mapped_df.to_csv(csv_path, index=False)

    # SDRF Export (TSV)
    sdrf_path = export_dir / "sdrf.tsv"
    sdrf_df = create_sdrf(mapped_df, sdrf_mapping)
    save_sdrf(sdrf_df, sdrf_path)

    # Add dataframe to the RO-Crate
    crate.add_file(
        str(csv_path),
        properties={
            "name": "OpenBIS metadata export (Ontology mapped)",
            "encodingFormat": "text/csv",
            "description": "Dataframe of openBIS MS & Samples metadata"
        }
    )

    # Add SDRF
    crate.add_file(
        str(sdrf_path),
        properties={
            "name": "Sample and Data Relationship Format (SDRF)",
            "encodingFormat": "text/tab-separated-values",
            "description": "SDRF file describing sample-to-assay relationships"
        }
    )

    protein_table = []

    # Download the MS protein table into the RO-Crate folder
    dataset_dir = export_dir / "datasets"
    dataset_dir.mkdir(exist_ok=True)

    for obj in objects:
        for ds in obj.get_datasets():
            
            ds_path = dataset_dir
            ds.download(destination=ds_path)

            # Add the Proteintable (TSV) as a file entity
            for file in ds_path.rglob("*.tsv"):

                file_entity = crate.add_file(
                    str(file),
                    properties={
                        "name": file.name,
                        "encodingFormat": "text/tab-separated-values",
                        "description": "Protein identification table"
                    }
                )

                msa_entity.append_to("hasPart", file_entity)

                # for export to shared volume (for neo4j import) 
                protein_table.append(file)

    # Write RO-Crate
    crate.write(export_dir)

    # JSON for neo4j
    metadata_file = export_dir / "ro-crate-metadata.json"

    shared_dir = Path("/data")
    shared_dir.mkdir(parents=True, exist_ok=True)

    safe_msa_id = msa_id.replace("#", "")   # Hashtag is causing problems when importing into n10s
    target_metadata = shared_dir / f"rocrate_{safe_msa_id}.json"

    shutil.copy(metadata_file, target_metadata)

    # If no protein table exists
    target_protein = None

    for file in protein_table: 
        target_protein = shared_dir / f"proteintable_{safe_msa_id}_{file.name}" 
        
        shutil.copy(file, target_protein)

    # RO-Crate Website
    subprocess.run(
        "rochtml ro-crate-metadata.json",
        cwd=export_dir,
        shell=True,
        check=True
    )

    # Create ZIP file
    zip_path = shutil.make_archive(
        base_name=str(export_dir),
        format="zip",
        root_dir=export_dir
    )

    # Target path in the shared volume
    target_zip = shared_dir / f"rocrate_{msa_id}.zip"

    # Move ZIP file
    shutil.move(zip_path, target_zip)

    # Delete temp
    shutil.rmtree(tmp_dir, ignore_errors=True)

    # Return all paths
    return str(target_metadata), str(target_zip), str(target_protein) if target_protein is not None else None
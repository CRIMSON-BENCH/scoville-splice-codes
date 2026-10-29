#!/usr/bin/env bash
# Upload Scoville Splice papers + data to Harvard Dataverse
# Usage: DATAVERSE_TOKEN=your_token bash upload_to_dataverse.sh
#
# Prerequisites:
#   1. Harvard Dataverse account at dataverse.harvard.edu
#   2. API token from Account → API Token
#   3. Set DATAVERSE_TOKEN environment variable
#
# Steps:
#   1. Creates a new dataset in your personal dataverse (or specify DATAVERSE_ALIAS)
#   2. Uploads all 12 PDFs
#   3. Uploads all data files
#   4. Prints the dataset URL and persistent ID for citation

set -euo pipefail

: "${DATAVERSE_TOKEN:?Set DATAVERSE_TOKEN=your_harvard_dataverse_api_token}"

DATAVERSE_SERVER="https://dataverse.harvard.edu"
DATAVERSE_ALIAS="${DATAVERSE_ALIAS:-your_dataverse_alias}"  # Your Dataverse collection alias
METADATA_FILE="$(dirname "$0")/dataverse_metadata.json"

PREPRINT_DIR="/Users/pford/Desktop/Scoville Splice/Capsaicin Design Platform/07-preprint"
DATA_DIR="/Users/pford/Desktop/Scoville Splice/scoville-splice-codes/data"

echo "=== Scoville Splice → Harvard Dataverse ==="
echo ""

# Step 1: Create the dataset
echo "Creating dataset..."
RESPONSE=$(curl -s -X POST \
    "$DATAVERSE_SERVER/api/dataverse/$DATAVERSE_ALIAS/datasets" \
    -H "X-Dataverse-key: $DATAVERSE_TOKEN" \
    -H "Content-Type: application/json" \
    --data-binary @"$METADATA_FILE")

DATASET_ID=$(echo "$RESPONSE" | python3 -c "import json,sys; d=json.load(sys.stdin); print(d['data']['id'])" 2>/dev/null)
PERSISTENT_ID=$(echo "$RESPONSE" | python3 -c "import json,sys; d=json.load(sys.stdin); print(d['data']['persistentId'])" 2>/dev/null)

if [ -z "$DATASET_ID" ]; then
    echo "ERROR creating dataset:"
    echo "$RESPONSE" | python3 -m json.tool 2>/dev/null || echo "$RESPONSE"
    exit 1
fi

echo "  Dataset created: $PERSISTENT_ID (ID: $DATASET_ID)"
echo ""

upload_file() {
    local filepath="$1"
    local label="$2"
    local category="$3"
    local fname
    fname=$(basename "$filepath")
    echo -n "  Uploading $fname..."
    RESULT=$(curl -s -X POST \
        "$DATAVERSE_SERVER/api/datasets/:persistentId/add?persistentId=$PERSISTENT_ID" \
        -H "X-Dataverse-key: $DATAVERSE_TOKEN" \
        -F "file=@$filepath;filename=$fname" \
        -F "jsonData={\"description\":\"$label\",\"categories\":[\"$category\"]}")
    if echo "$RESULT" | grep -q '"status":"OK"'; then
        echo " ✓"
    else
        echo " ✗"
        echo "  Error: $(echo "$RESULT" | python3 -c "import json,sys; d=json.load(sys.stdin); print(d.get('message','?'))" 2>/dev/null)"
    fi
}

# Step 2: Upload the 12 PDFs
echo "Uploading papers (PDFs)..."
# Use PDF/A versions if available, otherwise standard
for suffix in "_PDFA.pdf" ".pdf"; do
    PDF="$PREPRINT_DIR/Ford_2026_Computational_Design_Capsicum_Cultivars_Capsaicinoid_Biosynthesis${suffix}"
    [ -f "$PDF" ] && upload_file "$PDF" "Main paper: Computational Design of Ten Engineered Capsicum Cultivars" "Paper" && break
done
for suffix in "_PDFA.pdf" ".pdf"; do
    PDF="$PREPRINT_DIR/Ford_2026_Beyond_Peppers_Cross_Species_Capsaicinoid_Engineering${suffix}"
    [ -f "$PDF" ] && upload_file "$PDF" "Cross-species paper: Capsaicin Without Capsicum" "Paper" && break
done

# Product papers
for code in 0087 0088 0089 0090 0091 0092 0093 0094 0095 0096; do
    for f in "$PREPRINT_DIR/product_papers/"*"SS-${code}"*; do
        if [ -f "$f" ] && [[ "$f" == *"_PDFA.pdf" || "$f" == *".pdf" ]]; then
            upload_file "$f" "Product paper SS-${code}" "Paper"
            break
        fi
    done
done

# Step 3: Upload data files
echo ""
echo "Uploading data files..."
for datafile in "$DATA_DIR"/*.json "$DATA_DIR"/*.csv "$DATA_DIR"/*.tsv; do
    [ -f "$datafile" ] && upload_file "$datafile" "Scoville Splice computational data" "Data"
done

# Cross-species beyond_peppers/
for datafile in "$DATA_DIR/beyond_peppers/"*; do
    [ -f "$datafile" ] && upload_file "$datafile" "Cross-species FBA data (beyond_peppers)" "Data"
done

echo ""
echo "=== Upload complete ==="
echo ""
echo "Dataset URL: $DATAVERSE_SERVER/dataset.xhtml?persistentId=$PERSISTENT_ID"
echo "Persistent ID: $PERSISTENT_ID"
echo ""
echo "Next steps:"
echo "  1. Review the dataset at the URL above"
echo "  2. Add the persistent ID to README.md and Zenodo related identifiers"
echo "  3. Publish the dataset (manual action required)"

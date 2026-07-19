#!/usr/bin/env bash
#
# GeneAnalysis Docker Launcher (macOS / Linux)
# Shell equivalent of run_geneanalysis.bat for Windows users.
#
# Usage:
#   chmod +x run_geneanalysis.sh      # once, to make it executable
#   ./run_geneanalysis.sh
#
set -euo pipefail

# ----------------- DEFAULT CONFIGURATION -----------------
IMAGE_NAME="guillemp/geneanalysis-cosmos:latest"
DEFAULT_DATA_FOLDER="$HOME/GeneAnalysis/data"
CONTAINER_DATA_FOLDER="/app/data"
PORT=8501
# ---------------------------------------------------------

echo "==========================================="
echo "  GeneAnalysis Docker Launcher"
echo "==========================================="
echo

# Ask user to confirm the data folder (defaults to $DEFAULT_DATA_FOLDER).
DATA_FOLDER="$DEFAULT_DATA_FOLDER"

while true; do
    echo "The current data folder is:"
    echo "  $DATA_FOLDER"
    echo
    read -r -p "Is this correct? (Y/N): " ANSWER

    case "$ANSWER" in
        [Yy]*)
            break
            ;;
        [Nn]*)
            echo
            read -r -p "Enter the full path to the data folder: " NEWPATH
            DATA_FOLDER="$NEWPATH"
            echo
            ;;
        *)
            echo "Invalid input. Please enter Y or N."
            ;;
    esac
done

echo
echo "Starting Streamlit Docker container..."
echo "Image:      $IMAGE_NAME"
echo "Data mount: $DATA_FOLDER -> $CONTAINER_DATA_FOLDER"
echo "Port:       $PORT"
echo

# STREAMLIT_BROWSER_SERVER_ADDRESS=localhost makes Streamlit print
# "URL: http://localhost:8501" instead of the internal 0.0.0.0 address.
docker run \
    -p "${PORT}:${PORT}" \
    -v "${DATA_FOLDER}:${CONTAINER_DATA_FOLDER}" \
    -e STREAMLIT_BROWSER_SERVER_ADDRESS=localhost \
    "$IMAGE_NAME"

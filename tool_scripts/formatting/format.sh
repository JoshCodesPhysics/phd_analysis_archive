#!/bin/bash

CURRENT_PATH=$(pwd)
B2DSD_ACP_PATH=$(echo "$CURRENT_PATH" | sed -n 's|\(.*jhorswil_gitlab\).*|\1|p')
# Find all files in B2DSD_ACP_PATH and subsequent folder which end in .cpp, .hpp, .h, etc., as specified
# in the regular expression just below
# ignore the nlohmann json files
FILE_LIST="$(find "$B2DSD_ACP_PATH" -type f \
    \( -name "*.ino" -o -name "*.cpp" -o -name "*.c" -o -name "*.h" -o -name "*.hpp" -o -name "*.hh" \) \
    ! -path "*/nlohmann/*" \
    ! -path "*/*build*/*" \
    ! -path "*/__pychache__/*" \
    ! -path "*/*venv*/*" \
    ! \( -name "*json*" ! -name "read_jsons.cpp" ! -name "read_jsons.h" \))"

echo -e "C/C++ files found to format = \n\"\"\"\n$FILE_LIST\n\"\"\""

# Format each file.
#   NB: do NOT put quotes around `$FILE_LIST` below or else the `clang-format` command will 
#   mistakenly see the entire blob of newline-separated file names as a SINGLE file name instead 
#   of as a new-line separated list of *many* file names!
clang-format --verbose -i --style=file $FILE_LIST 

# Find all Python files in B2DSD_ACP_PATH and subsequent folders
PYTHON_FILE_LIST="$(find "$B2DSD_ACP_PATH" -type f -name "*.py" \
    ! -path "*/nlohmann/*" \
    ! -path "*/*build*/*" \
    ! -path "*/__pychache__/*" \
    ! -path "*/*venv*/*")"

echo -e "Python files found to format = \n\"\"\"\n$PYTHON_FILE_LIST\n\"\"\""

# Format each Python file using black
black $PYTHON_FILE_LIST

if [[ "$1" == "ci_test" ]]; then
    echo "Running in CI test mode..."
    if [[ -n $(git status --porcelain) ]]; then
        echo "Formatting issues were fixed! Please commit the changes."
        git diff > formatting_fixes.diff  # Save the changes for review
        exit 1  # Fail the CI job so the user knows to commit the fixes
    else
        echo "All code is correctly formatted!"
        git config --global user.name "GitLab Auto Format Bot"
        git config --global user.email "ci-bot@gitlab.com"

        git add .
        git commit -m "Auto-fix formatting issues"
        git push origin $(git rev-parse --abbrev-ref HEAD)
    fi
fi


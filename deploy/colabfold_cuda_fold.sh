#!/bin/sh
# Fold one protein with colabfold-cuda (github.com/sokrypton/colabfold-cuda) on the GPU that the HelixLoom server gave this job.
#
# The server runs a folding program as `PROGRAM input.fasta output.pdb` (see `--fold-command` in DEPLOY.md). This is one such program:
# it reads the residues of the FASTA file and runs one of colabfold-cuda's commands (`cf-ef2`, `cf-af2` or `cf-af3`), which writes the
# structure. The server has already limited the job to a single GPU through CUDA_VISIBLE_DEVICES.
#
# What the owner of the workstation sets (in the server's environment, never by a request):
#   COLABFOLD_CUDA_DIR       (needed) the folder where colabfold-cuda was cloned and built with `bash build.sh`
#   COLABFOLD_CUDA_MODEL     ef2 (the default: a fold from the sequence alone, no alignment), af2 or af3
#   COLABFOLD_CUDA_SEARCH    1 to add `--search` for af2 and af3: the sequence is then SENT to the ColabFold MMseqs2 server for an
#                            alignment and templates (without it AlphaFold's folds have no alignment and are poor). Default: 0
#   COLABFOLD_CUDA_WEIGHTS   a folder for the weights (colabfold-cuda's `--weights-dir`); its own default is ~/.cache/localfold
# A FASTA file of several records is folded as one complex (the records are the chains).
# AlphaFold 3's terms are DeepMind's, for academic non-commercial use: `cf-af3` asks for them to be accepted the first time it is run by
# hand; this script never accepts them. Each model's weights keep their own licence (colabfold-cuda's README, "Weights and their terms").
#
# Written from colabfold-cuda's README and the READMEs of cf-ef2 and cf-af2; NOT run against the real programs (no NVIDIA GPU where it was
# written, and nothing of colabfold-cuda was downloaded): the tests use a stand-in for `cf-ef2` that records its arguments.
set -eu

fail() {
    echo "colabfold_cuda_fold.sh: $1" >&2
    exit "${2:-1}"
}

[ "$#" -eq 2 ] || fail "usage: colabfold_cuda_fold.sh INPUT.fasta OUTPUT.pdb" 2
input=$1
output=$2
[ -r "$input" ] || fail "cannot read $input" 2

dir=${COLABFOLD_CUDA_DIR:-}
[ -n "$dir" ] || fail "COLABFOLD_CUDA_DIR is not set: name the folder where colabfold-cuda was built (bash build.sh)" 2
model=${COLABFOLD_CUDA_MODEL:-ef2}
case "$model" in
ef2 | af2 | af3) ;;
*) fail "COLABFOLD_CUDA_MODEL must be ef2, af2 or af3, not $model" 2 ;;
esac
program="$dir/cf-$model"
[ -x "$program" ] || fail "$program is not built or not runnable: run 'bash build.sh' in $dir" 1

# the residues, capitals, the records joined by ':' (chains); nothing but letters may reach the program
sequence=$(awk '/^>/ { if (records++) printf ":"; next } { gsub(/[ \t\r]/, ""); printf "%s", toupper($0) }' "$input")
case "$sequence" in
"" | :* | *: | *::* | *[!A-Z:]*) fail "$input holds no sequence of letters (or an empty record, or a character that is not a letter)" 2 ;;
esac

# the arguments are built in "$@", so that a folder with a space in its name stays one argument and an unused option is no empty one
set -- --sequence="$sequence" --out="$output"
if [ "${COLABFOLD_CUDA_SEARCH:-0}" = 1 ] && [ "$model" != ef2 ]; then
    set -- "$@" --search
fi
if [ -n "${COLABFOLD_CUDA_WEIGHTS:-}" ]; then
    set -- "$@" --weights-dir="$COLABFOLD_CUDA_WEIGHTS"
fi
# `exec`, so that the server stops the folding program itself, and not a shell that would leave it running, when the job is stopped
exec "$program" "$@"

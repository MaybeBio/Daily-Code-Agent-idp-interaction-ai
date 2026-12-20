#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 4 ]]; then
  echo "usage: $0 <group_label> <species_tsv> <run_id> <result_dir_name>" >&2
  exit 1
fi

GROUP_LABEL="$1"
SPECIES_TSV="$2"
RUN_ID="$3"
RESULT_DIR_NAME="$4"

PROJECT_ROOT="."
CODE_DIR="${PROJECT_ROOT}/code/s02_idr"
RUN_DIR="${PROJECT_ROOT}/run/s02_idr/${RUN_ID}"
WORK_DIR="${PROJECT_ROOT}/work/s02_idr/${RUN_ID}"
RESULT_DIR="${PROJECT_ROOT}/result/species/${RESULT_DIR_NAME}"
REPORT_DIR="${PROJECT_ROOT}/report/stage2"
PARSER="${CODE_DIR}/parse_mobidblite_interpro_main.py"
SUMMARIZER="${CODE_DIR}/summarize_stage2_group1.py"
MOBIDB_MAIN="./tools/MobiDB-lite/src/mobidb_lite/__main__.py"
CONDA_SH="./tools/conda/etc/profile.d/conda.sh"

mkdir -p "${RUN_DIR}"/{log,script,meta} \
         "${WORK_DIR}"/{input_fasta,raw_prediction_files,tmp,parsed} \
         "${RESULT_DIR}" \
         "${REPORT_DIR}"

cp "${SPECIES_TSV}" "${RUN_DIR}/meta/${GROUP_LABEL}_species.tsv"
cp "${PARSER}" "${RUN_DIR}/script/"
cp "${SUMMARIZER}" "${RUN_DIR}/script/"
cp "$0" "${RUN_DIR}/script/"

{
  echo "run_id=${RUN_ID}"
  echo "date=2026-03-28"
  echo "group=${GROUP_LABEL}"
  echo "predictor=MobiDB-lite 4.0"
  echo "predictor_output=interpro --extra"
  echo "main_idr_rule=feature == '-'"
} > "${RUN_DIR}/meta/run_manifest.txt"

source "${CONDA_SH}"
conda activate IDR

mapfile -t SPECIES_LINES < <(tail -n +2 "${SPECIES_TSV}")

for line in "${SPECIES_LINES[@]}"; do
  IFS=$'\t' read -r panel_id display_name scientific_label main_source_db main_release main_fasta_path <<< "${line}"
  printf '[%s] start %s %s\n' "$(date '+%F %T')" "${panel_id}" "${scientific_label}"
  species_work="${WORK_DIR}/${panel_id}"
  species_result="${RESULT_DIR}/${panel_id}"
  mkdir -p "${species_work}"/{input_fasta,raw_prediction_files,tmp,log} "${species_result}"

  if [[ -s "${species_result}/raw_idrs_main.tsv" && -s "${species_result}/${panel_id}.interpro_extra.tsv" ]]; then
    printf '[%s] skip %s %s (existing outputs found)\n' "$(date '+%F %T')" "${panel_id}" "${scientific_label}"
    continue
  fi

  fasta_out="${species_work}/input_fasta/${panel_id}.fa"
  interpro_out="${species_work}/raw_prediction_files/${panel_id}.interpro_extra.tsv"
  stdout_log="${species_work}/log/mobidb.stdout.log"
  stderr_log="${species_work}/log/mobidb.stderr.log"

  gzip -dc "${main_fasta_path}" > "${fasta_out}"

  python3 "${MOBIDB_MAIN}" \
    "${fasta_out}" \
    "${interpro_out}" \
    --format interpro \
    --extra \
    --threads 48 \
    --tempdir "${species_work}/tmp" \
    < /dev/null \
    > "${stdout_log}" 2> "${stderr_log}"

  cp "${interpro_out}" "${species_result}/"
  cp "${stdout_log}" "${species_result}/"
  cp "${stderr_log}" "${species_result}/"

  python3 "${PARSER}" \
    --input "${interpro_out}" \
    --fasta "${fasta_out}" \
    --panel-id "${panel_id}" \
    --display-name "${display_name}" \
    --scientific-label "${scientific_label}" \
    --source-db "${main_source_db}" \
    --source-release "${main_release}" \
    --output-main "${species_result}/raw_idrs_main.tsv" \
    --output-feature-summary "${species_result}/extra_feature_summary.tsv" \
    --output-qc "${species_result}/idr_qc_summary.tsv" \
    < /dev/null

  printf '[%s] done %s %s\n' "$(date '+%F %T')" "${panel_id}" "${scientific_label}"
done

printf '[%s] summarize %s outputs\n' "$(date '+%F %T')" "${GROUP_LABEL}"
python3 "${SUMMARIZER}" \
  --species-tsv "${SPECIES_TSV}" \
  --result-root "${RESULT_DIR}" \
  --output-main "${RESULT_DIR}/${GROUP_LABEL}_combined_raw_idrs_main.tsv" \
  --output-qc "${RESULT_DIR}/${GROUP_LABEL}_combined_idr_qc_summary.tsv" \
  --output-feature-summary "${RESULT_DIR}/${GROUP_LABEL}_combined_extra_feature_summary.tsv" \
  < /dev/null

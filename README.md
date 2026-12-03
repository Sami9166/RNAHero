# RNAHero

RNAHero는 질환명 입력으로 GEO 기반 bulk RNA-seq 연구를 탐색, 선별하고 edgeR과 scikit-learn을 활용해 바이오마커 후보를 발굴·검증하는 멀티 에이전트 시스템입니다.

데이콘 제 4회 인공지능(AI) 신약개발 경진대회(4th JUMP AI, fourth.py) 출품작

**47위 / 507팀**

## Introduction

최근 RNA-seq 기반 바이오마커 발굴은 신약개발 초기 단계에서 질병 타겟 탐색, 환자군 분류, 약물 후보 발굴 등에 널리 활용되고 있습니다. 하지만 현재 연구에서는 적절한 GEO 데이터셋을 찾아서 환자군과 대조군을 분류하고 raw count 데이터를 정제하여 차등발현 분석(edgeR)을 거친 후 내부 및 외부 검증, 결과 보고서를 작성하기까지 대부분의 과정을 연구자가 직접 수행해야 합니다. 이러한 과정은 많은 시간이 소요될 뿐 아니라 연구자의 경험에 따라 분석 결과의 재현성이 달라질 수 있다는 한계가 있습니다.

본 연구에서는 이러한 문제를 해결하기 위해 RNAHero라는 AI 에이전트를 제안합니다. RNAHero는 사용자가 질환명만 입력하면 GEO를 검색하는 과정부터 메타데이터 검증, 코호트 선정, edgeR 기반 DEG(Differentially expressed genes) 분석, 바이오마커 검증, AI 기반 비판적 평가 및 최종 보고서 생성까지 전 과정을 자율적으로 수행합니다. 반복적이고 시간이 많이 드는 RNA-seq 분석을 자동화해 연구자가 후보 바이오마커의 기능 탐색과 후속 실험 설계에 집중할 수 있게 합니다.

또한 본 에이전트는 내부 교차 검증과 외부 독립 코호트 검증을 포함한 신뢰성 중심의 바이오마커 발굴과 연구 재현성 향상을 목표로 합니다.

## Architecture

![RNAHero architecture](architecture.png)

GEO를 이용한 바이오마커 발굴에는 세 가지 문제가 있습니다. 먼저 GEO의 sample metadata는 연구자가 입력한 반정형 텍스트라 질환군과 대조군, 조직, 실험 조건을 일관되게 구분하기 어렵습니다. [Wang et al. (2019)](https://doi.org/10.1007/s12551-018-0490-8)은 GEO 재사용 과정에서 표준화된 metadata가 부족하다는 점을 다뤘고 [Lohr et al. (2015)](https://doi.org/10.1007/s00204-015-1632-4)은 잘못된 sample annotation이 실제 통계 결과에 영향을 줄 수 있음을 보였습니다.

RNAHero는 이 metadata 문제를 LLM 판단에만 맡기지 않습니다. Curator가 sample마다 읽어 낸 조직과 질환 용어를 표준 온톨로지 ID로 고정(grounding)하여 cohort 간 비교 가능성을 코드로 검증합니다. 조직은 [UBERON](https://obophenotype.github.io/uberon/), 질환은 [MONDO](https://mondo.monarchinitiative.org/)를 사용하고 조회는 EBI [Ontology Lookup Service(OLS)](https://www.ebi.ac.uk/ols4/)로 수행합니다.

한 cohort에서 찾은 후보가 다른 환자 집단이나 측정 플랫폼에서도 재현된다는 보장도 없습니다. 여기에 후보를 고르는 동안 external data를 반복해서 확인하면 평가 데이터에 맞춰지는 leakage가 생길 수 있습니다. RNA-seq 연구는 아니지만 [Rosenblatt et al. (2024)](https://doi.org/10.1038/s41467-024-46150-w)은 feature selection을 포함한 leakage가 예측 성능을 부풀릴 수 있음을 실험적으로 보였습니다. RNAHero는 이 세 문제를 metadata 검토, development cohort 교차 검증, held-out external cohort의 1회 평가로 나누어 다룹니다.

구현은 Python 3.11을 중심으로 Gemini API와 Google ADK, 로컬 NCBI GEO MCP server, R/Bioconductor의 edgeR, scikit-learn 검증 모듈을 연결하여 만들었습니다. LLM은 metadata 해석과 workflow 조정에 사용하고 후보 선정 및 성능 평가는 Python·R 코드에서 수행합니다. 때문에 에이전트가 임의로 FDR, cutoff, cohort 등을 바꿀 수 없습니다.

### Pipeline

```mermaid
flowchart TD
    A[Disease name] --> A2[MONDO grounding<br/>target disease ID]
    A2 --> B[GEO search]
    B --> C[Curator<br/>sample metadata review]
    C --> C2[Ontology grounding<br/>UBERON · MONDO via OLS]
    C2 --> D[3 development cohorts<br/>+ 1 held-out external cohort]
    D --> D2[Ontology check<br/>swap mismatched cohort]
    D2 --> E[Raw-count download<br/>and sample crosswalk]
    E --> F[edgeR on development cohorts]
    F --> G[Internal validation<br/>AUC · sensitivity · specificity]
    G --> H[Development critics]
    H -->|retryable issue| I[Unused cohort review<br/>and bounded reselection]
    I --> D2
    H -->|accepted or retry limit reached| J[Lock candidates]
    J --> K[External evaluation once]
    K --> L[Final critic]
    L --> M[GO · PCA · heatmap<br/>Markdown report]
```

external cohort는 후보 선택, 방향 결정, cutoff 조정에 쓰지 않습니다. 재선정도 development 결과와 critic이 반환한 사유만 보고 결정합니다.

실행 과정은 다음과 같습니다.

1. Orchestrator가 한글 또는 영어 질환명을 표준 영문 질환명과 GEO 제목에 쓰이는 동의어로 변환한 뒤 GEO 검색을 시작합니다. 표준 영문 질환명은 OLS에서 MONDO ID로 고정하며 이 ID가 이후 cohort 질환 검사의 기준이 됩니다. 검색 후보는 기본 25개를 검토합니다. GEO 검색, sample metadata 조회, raw-count 다운로드, column crosswalk, PCA·heatmap·GO 시각화는 모두 로컬 MCP server의 tool 호출로 수행합니다.
2. Curator가 GSM metadata를 읽고 case/control 근거를 sample 단위로 기록합니다. 같은 호출에서 sample의 조직 용어(`tissue_term`)와 case의 질환 용어(`disease_term`)도 함께 추출하므로 LLM 호출 수는 늘지 않습니다. 정규화 행렬이나 소수 count는 제외하며 count column과 GSM accession이 고유하게 대응될 때만 group을 배정합니다.
3. 추출된 용어는 OLS에서 UBERON·MONDO ID로 매핑합니다. Orchestrator가 3개 development cohort와 1개 external cohort를 고르면, 각 cohort의 대표 조직 ID(포함 sample의 최빈값)와 대표 질환 ID(포함 case의 최빈값)를 비교합니다. 조직이 다수와 다르거나 질환이 목표 질환 또는 그 하위 개념이 아니면 그 cohort를 같은 역할을 유지한 채 ID가 일치하는 미사용 eligible cohort로 교체합니다. 선정된 cohort는 `metadata.json`, `counts.csv`, `samples.csv`, `crosswalk.json`으로 정리합니다. 표본 구성이 불분명하면 분석을 강행하지 않습니다.
4. edgeR이 각 development cohort의 FDR, logFC, logCPM을 계산합니다. 각 cohort를 번갈아 discovery로 두고 나머지 두 cohort에서 AUC, sensitivity, specificity를 구합니다.
5. 내부 기준을 모두 통과한 후보를 lock한 뒤 external cohort에서 한 번만 평가합니다. 이 결과는 후보 선택이나 임계값 조정에 반영되지 않습니다.
6. Development Critic은 development cohort마다 한 번씩, 해당 cohort의 내부 검증 결과와 Curator가 남긴 sample 근거만 보고 문제를 reason code로 반환합니다. `max_loop_rounds`가 0이어도 이 점검은 수행합니다. 재시도 가능한 문제라면 Orchestrator가 사용하지 않은 cohort를 검토합니다. 반복 횟수는 `max_loop_rounds`로 제한됩니다.
7. 후보가 확정되면 Final Critic이 전체 검증을 읽기 전용으로 점검하고 Summarizer가 PCA, heatmap, GO enrichment와 Markdown 보고서를 생성합니다.

### Ontology Grounding

GEO metadata는 같은 조직이라도 "lung", "pulmonary tissue", "adjacent normal lung"처럼 표기가 제각각입니다. RNAHero는 이 텍스트를 표준 온톨로지 ID로 바꾸어 비교합니다.

| 대상 | 온톨로지 | 예시 |
| --- | --- | --- |
| 조직·기관 | UBERON | `lung` → `UBERON:0002048` |
| 질환 | MONDO | `lung adenocarcinoma` → `MONDO:0005061` |

- **엄격한 매칭:** OLS 검색 결과 중 label 또는 exact synonym이 용어와 정확히 일치할 때만 ID를 채택합니다. 애매한 매칭으로 잘못된 ID가 붙는 것보다 `no_match`로 남기는 쪽을 택합니다.
- **계층 관계:** 조직은 기준 ID와 같거나 조상·자손 관계면 일치로 봅니다. 질환은 목표 질환과 같거나 그 하위 개념이어야 합니다. 예를 들어 목표가 lung adenocarcinoma일 때 non-small cell lung carcinoma cohort는 더 넓은 개념이므로 불일치입니다.
- **검증 장치이지 관문이 아닙니다:** OLS 장애나 매핑 실패(`ols_unavailable`, `no_match`, `no_term`)는 cohort를 제외하지 않고 `ontology_unmapped`로만 기록합니다. ID가 확인된 불일치만 cohort 교체로 이어지며 대체 cohort가 없거나 기준 조직을 정할 수 없으면(동률) `ontology_mismatch`를 남기고 진행합니다.

결과는 `provenance/ontology_check.json`에 저장되며 실제로 분석되는 cohort 기준의 조직·질환 ID, 일관성 판정, 매핑률, 교체 내역(`swapped`)을 담습니다. 조회 결과는 `.rnahero/ontology_cache.json`에 캐시합니다.

### Components

| Component | Responsibility | Does not change |
| --- | --- | --- |
| NCBI GEO MCP server | 연구 검색, GSM metadata 수집, raw-count 다운로드, column crosswalk, R 시각화 | 바이오마커 결론 |
| Gemini Curator | 최대 4개 연구를 한 묶음으로 검토하고 sample별 포함 근거를 기록 | edgeR 결과와 검증 기준 |
| Ontology grounding | Curator 용어를 UBERON·MONDO ID로 매핑, cohort 간 조직·질환 일관성 검사, 불일치 cohort 교체 | Curator의 case/control 판정, edgeR 결과 |
| Orchestrator | 질환명의 영문 검색어 변환, 3개 development와 1개 external cohort 선택, 재시도 예산 관리 | held-out 결과를 이용한 후보 선택 |
| edgeR | 차등발현 분석과 log-CPM 산출 | cohort 역할 |
| scikit-learn validation | ROC AUC와 confusion matrix 기반 sensitivity·specificity 계산 | FDR, 방향, cutoff |
| Development Critic | cohort별 내부 검증, sample 구성 근거, cohort 간 발현 방향 일치를 사유 코드로 반환 | external 결과 평가 |
| Final Critic | 확정된 내부·외부 검증의 한계와 해석 가능성 점검 | 후보 순위와 기준 |
| Summarizer | 고정된 결과와 그림 경로를 Markdown 보고서로 정리 | 후보 재순위화 |



## Requirements

- Python 3.11 이상
- R 및 `edgeR` 패키지
- Gemini API key: 자동 cohort 검토와 보고서 작성에 필요하며 수동 pipeline만 실행할 때는 선택 사항

R에서 edgeR를 설치합니다.

```r
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install("edgeR")
```

## Installation

```powershell
cd .\RNAHero
python -m venv .venv
.\.venv\Scripts\python -m pip install -e ".[agent]"
```

프로젝트 루트의 `.env`에 Gemini 설정을 추가합니다.

```text
GEMINI_API_KEY=your_key
GEMINI_MODEL=gemini-3.5-flash-lite
```

NCBI E-utilities의 호출 한도를 높이고 싶다면 다음 값도 설정할 수 있습니다.

```text
NCBI_API_KEY=your_ncbi_key
NCBI_EMAIL=you@example.com
```

## Quick Start

```powershell
.\.venv\Scripts\rnahero.exe run "lung adenocarcinoma" --output output --max-loop-rounds 2
```

`--max-loop-rounds`는 development cohort 재선정 횟수입니다. 기본값은 2이며 재시도하지 않으려면 0을 지정합니다. 0으로 두어도 development critic 점검과 held-out 평가 순서는 같습니다.

질환명은 한글로도 입력할 수 있습니다. Orchestrator가 영문 질환명과 동의어로 바꾼 뒤 GEO를 검색합니다. 변환 결과는 `run_manifest.json`의 `search_terms`에 남습니다.

분석이 끝나면 뷰어가 자동으로 열립니다. 원격 서버에서 분석만 돌릴 때는 `--no-view`를 지정합니다.

저장된 결과는 언제든 다시 열 수 있습니다. `view`는 분석을 실행하지 않고 `--output` 디렉터리만 읽습니다.

```powershell
.\.venv\Scripts\rnahero.exe view output
.\.venv\Scripts\rnahero.exe view runs --list
.\.venv\Scripts\rnahero.exe view output --show cohorts,markers,pca
```

`--show`로 볼 항목을 고릅니다. 선택할 수 있는 값은 `cohorts`, `markers`, `pca`, `heatmap`, `go`, `critic`, `report`, `files`이며 기본값은 전부입니다. `--list`는 하위 디렉터리에서 완료된 실행을 찾아 나열합니다. 브라우저는 자동으로 열립니다. 열지 않으려면 `--no-browser`를 지정합니다.

중단된 분석은 저장된 GEO 파일과 완료된 edgeR 결과를 재사용합니다.

```powershell
.\.venv\Scripts\rnahero.exe resume --output output
```

분석 결과에서 보고서와 그림만 다시 만들 수도 있습니다.

```powershell
.\.venv\Scripts\rnahero.exe summarize --output output
```

## Evaluation

### Evaluation Dataset

평가 데이터는 development cohort와 held-out external cohort로 분리합니다. 서로 독립적인 GEO bulk RNA-seq 연구 3개를 development cohort로 사용하고, 각 cohort를 한 번씩 discovery로 두어 나머지 두 cohort에서 내부 검증합니다. 후보 선정에는 external cohort를 사용하지 않고 내부 검증을 마친 후보만 마지막에 평가합니다.

### Agent Evaluation

최종 AUC만 확인하지 않고 각 agent가 맡은 일을 제대로 수행했는지도 함께 기록합니다.

| Agent | Evaluation |
| --- | --- |
| Orchestrator | Curator 호출, 단계 전환, cohort 재선정과 `max_loop_rounds` 준수 여부 |
| Curator | metadata 근거의 출처, case/control 판정, 불확실한 sample의 제외 여부 |
| Development Critic | reason code의 적절성, 내부 검증과 cohort 재현성 문제 식별 여부 |
| Final Critic | 내부·외부 검증 결과와 통계적 한계를 읽기 전용으로 점검했는지 여부 |
| Summarizer | 최종 Markdown 보고서 생성, PCA·heatmap·GO enrichment 포함 여부 |

각 실행의 agent 호출과 결정은 `run_manifest.json`, `curator_assessments.json`, `critic_GSE...json`, `critic_report.json`에 나뉘어 저장됩니다.

### Biomarker Metrics

자동 실행에서는 다음 네 기준을 사용합니다.

| Metric | Threshold |
| --- | ---: |
| FDR | ≤ 0.05 |
| ROC AUC | ≥ 0.80 |
| Sensitivity | ≥ 0.70 |
| Specificity | ≥ 0.70 |

각 discovery cohort에서 나온 후보를 나머지 두 development cohort에 적용합니다. 두 검증 cohort가 모든 기준을 통과해야 후보를 잠급니다. 외부 평가는 이 과정이 끝난 뒤 실행되므로 결과가 후보 선택에 거꾸로 영향을 주지 않습니다.

### Critic Review

Critic은 성능이 좋은 결과만 요약하지 않고 cohort 선정, sample 구성, 내부·외부 검증, 재현성 한계를 함께 확인합니다. 재시도 가능한 사유는 `cohort_selection`, `insufficient_internal_validation`, `reproducibility_gap`, `no_locked_candidates`입니다. `external_validation_gap`처럼 external 평가에서 발견된 문제는 development cohort 재선정으로 이어지지 않습니다. Critic은 통계 결과를 대신하지 않습니다. 결과를 어디까지 해석할 수 있는지 드러내는 역할을 합니다.

### Ontology Grounding Example

lung adenocarcinoma 실행에서 Curator가 포함한 sample 73개 중 68개(93%)의 조직, case 44개 전부의 질환이 ID로 매핑되었습니다. 이 과정에서 GSE293159가 원발 종양(`UBERON:0002048`)과 뇌 전이(`UBERON:0000955`) sample을 4:4로 섞고 있음이 드러났으며 대표 조직을 정할 수 없어 `ontology_unmapped`로 표시되었습니다.

## Output Layout

```text
output/
  report/
    summary_report.md
    figures/GSE.../
      top5_pca.png
      top5_heatmap.png

  cohorts/GSE.../
    metadata.json
    raw/
    input/
      counts.csv
      samples.csv
      crosswalk.json

  analysis/
    biomarkers.json
    biomarkers.csv
    candidate_scores.csv
    cohorts/GSE.../edgeR/
      edger_results.csv
      logcpm.csv
    validation/
      internal_validation.json
      internal_validation.csv
      external_validation.json
      external_validation.csv
      validation_report.json
      critic_GSE...json
      critic_report.json
    go/GSE.../
      go_enrichment.csv
      go_dotplot.png

  provenance/
    search_results.json
    curator_assessments.json
    ontology_check.json
    cohorts.json
    analysis_config.json
    prompts.jsonl
    run_manifest.json
    loop_1_curator_assessments.json
```

`loop_*_curator_assessments.json`은 재시도가 실제로 일어났을 때만 생깁니다. 파일에는 새로 검토한 cohort와 Curator의 판정 근거가 함께 저장됩니다.

`prompts.jsonl`에는 호출 순서, 단계 이름, 반복 회차, 모델명과 함께 각 LLM 호출에 사용한 프롬프트 전문이 한 줄에 하나씩 저장됩니다. `run_manifest.json`의 `api_budget.events`는 같은 호출을 `sequence`와 `prompt_chars`로만 가리켜 manifest 크기를 유지합니다.

## Manual Pipeline

이미 준비한 count matrix가 있다면 GEO 검색과 에이전트 재선정을 건너뛰고 분석 모듈만 실행할 수 있습니다. count 파일의 첫 열은 `gene_id`, 나머지 열은 정수 raw count여야 합니다. sample sheet 형식은 `sample_id,group`이며 group은 `case` 또는 `control`입니다.

```json
{
  "fdr": 0.05,
  "min_validation_auc": 0.8,
  "min_validation_sensitivity": 0.7,
  "min_validation_specificity": 0.7,
  "output_dir": "outputs/cohorts",
  "validation_output_dir": "outputs/validation",
  "development": [
    {"name": "dev1", "counts": "data/dev1_counts.csv", "samples": "data/dev1_samples.csv"},
    {"name": "dev2", "counts": "data/dev2_counts.csv", "samples": "data/dev2_samples.csv"},
    {"name": "dev3", "counts": "data/dev3_counts.csv", "samples": "data/dev3_samples.csv"}
  ],
  "external": {"name": "external", "counts": "data/external_counts.csv", "samples": "data/external_samples.csv"}
}
```

```powershell
.\.venv\Scripts\rnahero.exe pipeline config.json
```

수동 pipeline 명령은 cohort 재선정 없이 development 검증과 external 평가를 한 번 실행합니다.

## Limitations

- GEO metadata만으로 독립 환자 case/control 구성이 확인되지 않으면 분석은 `needs_cohort_review`에서 멈춥니다.
- gene symbol과 Ensembl ID 매핑이 되지 않은 후보는 검증에서 제외됩니다.
- GO enrichment는 primary development cohort의 FDR 통과 DEG를 바탕으로 하므로 cohort-specific한 결과입니다.
- 온톨로지 매핑은 정확 일치만 허용하므로 "Resected lung tissue"처럼 수식어가 붙은 용어는 매핑되지 않습니다. 이런 sample은 cohort 대표 ID 계산에서 빠집니다.
- 온톨로지 검사는 EBI OLS에 의존합니다. OLS에 접속할 수 없으면 검사를 건너뛰고 `ontology_unmapped`로 기록합니다.

## Tests

```powershell
$env:PYTHONPATH = "src"
.\.venv\Scripts\python -m unittest discover -s tests -v
```

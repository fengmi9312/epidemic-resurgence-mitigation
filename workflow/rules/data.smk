import subprocess
from pathlib import Path

SPATIAL_MIXING_CONFIG = "config/preprocessing/spatial_mixing_inputs.yaml"
SPATIAL_MIXING_SCRIPT = "data_pipeline/preprocessing/build_spatial_mixing_inputs.py"
SPATIAL_MIXING_VALIDATOR = "data_pipeline/validation/validate_spatial_mixing_workbook.py"
SPATIAL_MIXING_CORE = "data_pipeline/preprocessing/direct_formula_core.py"
SPATIAL_MIXING_LOADER = "src/data_loaders/spatial_mixing.py"
SPATIAL_MIXING = config["preprocessing"]
SPATIAL_MIXING_INPUTS = SPATIAL_MIXING["inputs"]
SPATIAL_MIXING_OUTPUTS = SPATIAL_MIXING["outputs"]
MOBILITY_DIR = Path(SPATIAL_MIXING_INPUTS["mobility_dir"])
MOBILITY_INPUT_FILES = sorted(str(path) for path in MOBILITY_DIR.glob("*_mobility.csv"))

PROVINCE_SPATIAL_MIXING_CONFIG = "config/preprocessing/province_spatial_mixing_inputs.yaml"
PROVINCE_SPATIAL_MIXING_SCRIPT = "data_pipeline/preprocessing/build_province_spatial_mixing_inputs.py"
PROVINCE_SPATIAL_MIXING = config["province_preprocessing"]
PROVINCE_SPATIAL_MIXING_INPUTS = PROVINCE_SPATIAL_MIXING["inputs"]
PROVINCE_SPATIAL_MIXING_OUTPUTS = PROVINCE_SPATIAL_MIXING["outputs"]
PROVINCE_MOBILITY_DIR = Path(PROVINCE_SPATIAL_MIXING_INPUTS["mobility_dir"])
PROVINCE_MOBILITY_INPUT_FILES = sorted(
    str(path) for path in PROVINCE_MOBILITY_DIR.glob("*_mobility.csv")
)

AGE_REGION_MIXING_CONFIG = "config/preprocessing/age_region_mixing_inputs.yaml"
AGE_REGION_MIXING_SCRIPT = "data_pipeline/preprocessing/build_age_region_mixing_inputs.py"
AGE_REGION_MIXING_VALIDATOR = "data_pipeline/validation/validate_age_region_mixing_inputs.py"
AGE_REGION_MIXING_LOADER = "src/data_loaders/age_region_mixing.py"
AGE_REGION_MIXING_LOADER_INIT = "src/data_loaders/__init__.py"
AGE_REGION_MIXING = config["age_region_preprocessing"]
AGE_REGION_MIXING_INPUTS = AGE_REGION_MIXING["inputs"]
AGE_REGION_MIXING_OUTPUTS = AGE_REGION_MIXING["outputs"]
AGE_REGION_CONTACT_DIR = Path(AGE_REGION_MIXING_INPUTS["contact_dir"])
AGE_REGION_CONTACT_STEMS = (
    "MUestimates_all_locations",
    "MUestimates_home",
    "MUestimates_school",
    "MUestimates_work",
    "MUestimates_other_locations",
)
AGE_REGION_CONTACT_FILES = [
    str(AGE_REGION_CONTACT_DIR / f"{stem}_{part}.xlsx")
    for stem in AGE_REGION_CONTACT_STEMS
    for part in (1, 2)
]

rule preprocessing:
    input:
        SPATIAL_MIXING_OUTPUTS["complete_validation"],
        SPATIAL_MIXING_OUTPUTS["smoke_validation"],
        PROVINCE_SPATIAL_MIXING_OUTPUTS["complete_validation"],
        PROVINCE_SPATIAL_MIXING_OUTPUTS["smoke_validation"],
        AGE_REGION_MIXING_OUTPUTS["complete_validation"],
        AGE_REGION_MIXING_OUTPUTS["smoke_validation"],

rule city_preprocessing:
    input:
        SPATIAL_MIXING_OUTPUTS["complete_validation"],
        SPATIAL_MIXING_OUTPUTS["smoke_validation"],

rule province_preprocessing:
    input:
        PROVINCE_SPATIAL_MIXING_OUTPUTS["complete_validation"],
        PROVINCE_SPATIAL_MIXING_OUTPUTS["smoke_validation"],

rule age_region_preprocessing:
    input:
        AGE_REGION_MIXING_OUTPUTS["complete_validation"],
        AGE_REGION_MIXING_OUTPUTS["smoke_validation"],

rule spatial_mixing_complete:
    input:
        manifest=str(MOBILITY_DIR / "unit_manifest.csv"),
        mobility=MOBILITY_INPUT_FILES,
        population=SPATIAL_MIXING_INPUTS["population_csv"],
        coordinates=SPATIAL_MIXING_INPUTS["coordinate_csv"],
        yearbook=SPATIAL_MIXING_INPUTS["built_up_area_xls"],
        config=SPATIAL_MIXING_CONFIG,
        script=SPATIAL_MIXING_SCRIPT,
        core=SPATIAL_MIXING_CORE,
        loader=SPATIAL_MIXING_LOADER,
    output:
        workbook=SPATIAL_MIXING_OUTPUTS["complete_workbook"],
        metadata=SPATIAL_MIXING_OUTPUTS["complete_metadata"],
    log:
        "logs/data_pipeline/spatial_mixing_complete.log"
    run:
        Path(log[0]).parent.mkdir(parents=True, exist_ok=True)
        command = [ANALYSIS_PYTHON, input.script, "--config", input.config, "--profile", "complete", "--overwrite"]
        with open(log[0], "w", encoding="utf-8") as handle:
            subprocess.run(command, check=True, stdout=handle, stderr=subprocess.STDOUT, text=True)

rule validate_spatial_mixing_complete:
    input:
        workbook=SPATIAL_MIXING_OUTPUTS["complete_workbook"],
        validator=SPATIAL_MIXING_VALIDATOR,
        loader=SPATIAL_MIXING_LOADER,
    output:
        SPATIAL_MIXING_OUTPUTS["complete_validation"]
    log:
        "logs/data_pipeline/validate_spatial_mixing_complete.log"
    shell:
        '"{ANALYSIS_PYTHON}" "{input.validator}" --input "{input.workbook}" --output "{output}" > "{log}" 2>&1'

rule spatial_mixing_smoke:
    input:
        complete=SPATIAL_MIXING_OUTPUTS["complete_workbook"],
        validation=SPATIAL_MIXING_OUTPUTS["complete_validation"],
        config=SPATIAL_MIXING_CONFIG,
        script=SPATIAL_MIXING_SCRIPT,
        core=SPATIAL_MIXING_CORE,
        loader=SPATIAL_MIXING_LOADER,
    output:
        workbook=SPATIAL_MIXING_OUTPUTS["smoke_workbook"],
        metadata=SPATIAL_MIXING_OUTPUTS["smoke_metadata"],
    log:
        "logs/data_pipeline/spatial_mixing_smoke.log"
    run:
        Path(log[0]).parent.mkdir(parents=True, exist_ok=True)
        command = [ANALYSIS_PYTHON, input.script, "--config", input.config, "--profile", "smoke", "--overwrite"]
        with open(log[0], "w", encoding="utf-8") as handle:
            subprocess.run(command, check=True, stdout=handle, stderr=subprocess.STDOUT, text=True)

rule validate_spatial_mixing_smoke:
    input:
        workbook=SPATIAL_MIXING_OUTPUTS["smoke_workbook"],
        validator=SPATIAL_MIXING_VALIDATOR,
        loader=SPATIAL_MIXING_LOADER,
    output:
        SPATIAL_MIXING_OUTPUTS["smoke_validation"]
    log:
        "logs/data_pipeline/validate_spatial_mixing_smoke.log"
    shell:
        '"{ANALYSIS_PYTHON}" "{input.validator}" --input "{input.workbook}" --output "{output}" > "{log}" 2>&1'

rule province_spatial_mixing_complete:
    input:
        manifest=str(PROVINCE_MOBILITY_DIR / "unit_manifest.csv"),
        mobility=PROVINCE_MOBILITY_INPUT_FILES,
        population=PROVINCE_SPATIAL_MIXING_INPUTS["population_csv"],
        config=PROVINCE_SPATIAL_MIXING_CONFIG,
        script=PROVINCE_SPATIAL_MIXING_SCRIPT,
        shared_builder=SPATIAL_MIXING_SCRIPT,
        core=SPATIAL_MIXING_CORE,
        loader=SPATIAL_MIXING_LOADER,
    output:
        workbook=PROVINCE_SPATIAL_MIXING_OUTPUTS["complete_workbook"],
        metadata=PROVINCE_SPATIAL_MIXING_OUTPUTS["complete_metadata"],
    log:
        "logs/data_pipeline/province_spatial_mixing_complete.log"
    run:
        Path(log[0]).parent.mkdir(parents=True, exist_ok=True)
        command = [ANALYSIS_PYTHON, input.script, "--config", input.config, "--profile", "complete", "--overwrite"]
        with open(log[0], "w", encoding="utf-8") as handle:
            subprocess.run(command, check=True, stdout=handle, stderr=subprocess.STDOUT, text=True)

rule validate_province_spatial_mixing_complete:
    input:
        workbook=PROVINCE_SPATIAL_MIXING_OUTPUTS["complete_workbook"],
        validator=SPATIAL_MIXING_VALIDATOR,
        loader=SPATIAL_MIXING_LOADER,
    output:
        PROVINCE_SPATIAL_MIXING_OUTPUTS["complete_validation"]
    log:
        "logs/data_pipeline/validate_province_spatial_mixing_complete.log"
    shell:
        '"{ANALYSIS_PYTHON}" "{input.validator}" --input "{input.workbook}" --output "{output}" > "{log}" 2>&1'

rule province_spatial_mixing_smoke:
    input:
        complete=PROVINCE_SPATIAL_MIXING_OUTPUTS["complete_workbook"],
        validation=PROVINCE_SPATIAL_MIXING_OUTPUTS["complete_validation"],
        config=PROVINCE_SPATIAL_MIXING_CONFIG,
        script=PROVINCE_SPATIAL_MIXING_SCRIPT,
        shared_builder=SPATIAL_MIXING_SCRIPT,
        core=SPATIAL_MIXING_CORE,
        loader=SPATIAL_MIXING_LOADER,
    output:
        workbook=PROVINCE_SPATIAL_MIXING_OUTPUTS["smoke_workbook"],
        metadata=PROVINCE_SPATIAL_MIXING_OUTPUTS["smoke_metadata"],
    log:
        "logs/data_pipeline/province_spatial_mixing_smoke.log"
    run:
        Path(log[0]).parent.mkdir(parents=True, exist_ok=True)
        command = [ANALYSIS_PYTHON, input.script, "--config", input.config, "--profile", "smoke", "--overwrite"]
        with open(log[0], "w", encoding="utf-8") as handle:
            subprocess.run(command, check=True, stdout=handle, stderr=subprocess.STDOUT, text=True)

rule validate_province_spatial_mixing_smoke:
    input:
        workbook=PROVINCE_SPATIAL_MIXING_OUTPUTS["smoke_workbook"],
        validator=SPATIAL_MIXING_VALIDATOR,
        loader=SPATIAL_MIXING_LOADER,
    output:
        PROVINCE_SPATIAL_MIXING_OUTPUTS["smoke_validation"]
    log:
        "logs/data_pipeline/validate_province_spatial_mixing_smoke.log"
    shell:
        '"{ANALYSIS_PYTHON}" "{input.validator}" --input "{input.workbook}" --output "{output}" > "{log}" 2>&1'

rule age_region_mixing_complete:
    input:
        contacts=AGE_REGION_CONTACT_FILES,
        population=AGE_REGION_MIXING_INPUTS["population_workbook"],
        config=AGE_REGION_MIXING_CONFIG,
        script=AGE_REGION_MIXING_SCRIPT,
        loader=AGE_REGION_MIXING_LOADER,
        loader_init=AGE_REGION_MIXING_LOADER_INIT,
    output:
        dataset=AGE_REGION_MIXING_OUTPUTS["complete_npz"],
        metadata=AGE_REGION_MIXING_OUTPUTS["complete_metadata"],
    log:
        "logs/data_pipeline/age_region_mixing_complete.log"
    run:
        Path(log[0]).parent.mkdir(parents=True, exist_ok=True)
        command = [ANALYSIS_PYTHON, input.script, "--config", input.config, "--profile", "complete", "--overwrite"]
        with open(log[0], "w", encoding="utf-8") as handle:
            subprocess.run(command, check=True, stdout=handle, stderr=subprocess.STDOUT, text=True)

rule validate_age_region_mixing_complete:
    input:
        dataset=AGE_REGION_MIXING_OUTPUTS["complete_npz"],
        metadata=AGE_REGION_MIXING_OUTPUTS["complete_metadata"],
        validator=AGE_REGION_MIXING_VALIDATOR,
        loader=AGE_REGION_MIXING_LOADER,
        loader_init=AGE_REGION_MIXING_LOADER_INIT,
    output:
        AGE_REGION_MIXING_OUTPUTS["complete_validation"]
    log:
        "logs/data_pipeline/validate_age_region_mixing_complete.log"
    shell:
        '"{ANALYSIS_PYTHON}" "{input.validator}" --input "{input.dataset}" --output "{output}" --expected-profile complete > "{log}" 2>&1'

rule age_region_mixing_smoke:
    input:
        complete=AGE_REGION_MIXING_OUTPUTS["complete_npz"],
        complete_metadata=AGE_REGION_MIXING_OUTPUTS["complete_metadata"],
        validation=AGE_REGION_MIXING_OUTPUTS["complete_validation"],
        config=AGE_REGION_MIXING_CONFIG,
        script=AGE_REGION_MIXING_SCRIPT,
        loader=AGE_REGION_MIXING_LOADER,
        loader_init=AGE_REGION_MIXING_LOADER_INIT,
    output:
        dataset=AGE_REGION_MIXING_OUTPUTS["smoke_npz"],
        metadata=AGE_REGION_MIXING_OUTPUTS["smoke_metadata"],
    log:
        "logs/data_pipeline/age_region_mixing_smoke.log"
    run:
        Path(log[0]).parent.mkdir(parents=True, exist_ok=True)
        command = [ANALYSIS_PYTHON, input.script, "--config", input.config, "--profile", "smoke", "--overwrite"]
        with open(log[0], "w", encoding="utf-8") as handle:
            subprocess.run(command, check=True, stdout=handle, stderr=subprocess.STDOUT, text=True)

rule validate_age_region_mixing_smoke:
    input:
        dataset=AGE_REGION_MIXING_OUTPUTS["smoke_npz"],
        metadata=AGE_REGION_MIXING_OUTPUTS["smoke_metadata"],
        validator=AGE_REGION_MIXING_VALIDATOR,
        loader=AGE_REGION_MIXING_LOADER,
        loader_init=AGE_REGION_MIXING_LOADER_INIT,
    output:
        AGE_REGION_MIXING_OUTPUTS["smoke_validation"]
    log:
        "logs/data_pipeline/validate_age_region_mixing_smoke.log"
    shell:
        '"{ANALYSIS_PYTHON}" "{input.validator}" --input "{input.dataset}" --output "{output}" --expected-profile smoke > "{log}" 2>&1'

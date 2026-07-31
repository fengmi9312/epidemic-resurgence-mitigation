import subprocess
from pathlib import Path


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

IFR_CONFIG = "config/preprocessing/infection_fatality_rate.yaml"
IFR_SCRIPT = "data_pipeline/preprocessing/build_infection_fatality_rate.py"
IFR_VALIDATOR = "data_pipeline/validation/validate_infection_fatality_rate.py"
IFR = config["infection_fatality_rate_preprocessing"]
IFR_INPUTS = IFR["inputs"]
IFR_OUTPUTS = IFR["outputs"]

LIFE_EXPECTANCY_CONFIG = "config/preprocessing/life_expectancy.yaml"
LIFE_EXPECTANCY_SCRIPT = "data_pipeline/preprocessing/build_life_expectancy_yll.py"
LIFE_EXPECTANCY_VALIDATOR = "data_pipeline/validation/validate_life_expectancy_yll.py"
LIFE_EXPECTANCY = config["life_expectancy_preprocessing"]
LIFE_EXPECTANCY_INPUTS = LIFE_EXPECTANCY["inputs"]
LIFE_EXPECTANCY_OUTPUTS = LIFE_EXPECTANCY["outputs"]


rule preprocessing:
    input:
        AGE_REGION_MIXING_OUTPUTS["complete_validation"],
        AGE_REGION_MIXING_OUTPUTS["smoke_validation"],
        IFR_OUTPUTS["validation"],
        LIFE_EXPECTANCY_OUTPUTS["validation"],


rule age_region_preprocessing:
    input:
        AGE_REGION_MIXING_OUTPUTS["complete_validation"],
        AGE_REGION_MIXING_OUTPUTS["smoke_validation"],


rule infection_fatality_rate_preprocessing:
    input:
        IFR_OUTPUTS["validation"],


rule life_expectancy_preprocessing:
    input:
        LIFE_EXPECTANCY_OUTPUTS["validation"],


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
        "data_pipeline/logs/age_region_mixing_complete.log"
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
        "data_pipeline/logs/validate_age_region_mixing_complete.log"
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
        "data_pipeline/logs/age_region_mixing_smoke.log"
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
        "data_pipeline/logs/validate_age_region_mixing_smoke.log"
    shell:
        '"{ANALYSIS_PYTHON}" "{input.validator}" --input "{input.dataset}" --output "{output}" --expected-profile smoke > "{log}" 2>&1'


rule build_infection_fatality_rate:
    input:
        source=IFR_INPUTS["source_xml"],
        config=IFR_CONFIG,
        script=IFR_SCRIPT,
    output:
        integer_age_curve=IFR_OUTPUTS["integer_age_curve"],
        wpp_five_year_curve=IFR_OUTPUTS["wpp_five_year_curve"],
        metadata=IFR_OUTPUTS["metadata"],
    log:
        "data_pipeline/logs/build_infection_fatality_rate.log"
    run:
        Path(log[0]).parent.mkdir(parents=True, exist_ok=True)
        command = [ANALYSIS_PYTHON, "-m", "data_pipeline.preprocessing.build_infection_fatality_rate", "--config", input.config, "--overwrite"]
        with open(log[0], "w", encoding="utf-8") as handle:
            subprocess.run(command, check=True, stdout=handle, stderr=subprocess.STDOUT, text=True)


rule validate_infection_fatality_rate:
    input:
        integer_age_curve=IFR_OUTPUTS["integer_age_curve"],
        wpp_five_year_curve=IFR_OUTPUTS["wpp_five_year_curve"],
        metadata=IFR_OUTPUTS["metadata"],
        validator=IFR_VALIDATOR,
    output:
        IFR_OUTPUTS["validation"]
    log:
        "data_pipeline/logs/validate_infection_fatality_rate.log"
    shell:
        '"{ANALYSIS_PYTHON}" "{input.validator}" --integer-age-curve "{input.integer_age_curve}" --wpp-five-year-curve "{input.wpp_five_year_curve}" --metadata "{input.metadata}" --output "{output}" > "{log}" 2>&1'


rule build_life_expectancy_yll:
    input:
        who_life=LIFE_EXPECTANCY_INPUTS["who_life_expectancy_json"],
        who_country=LIFE_EXPECTANCY_INPUTS["who_country_dimension_json"],
        taiwan=LIFE_EXPECTANCY_INPUTS["taiwan_life_table_workbook"],
        hong_kong=LIFE_EXPECTANCY_INPUTS["hong_kong_life_tables_pdf"],
        age_catalogue=LIFE_EXPECTANCY_INPUTS["age_region_catalogue"],
        population=LIFE_EXPECTANCY_INPUTS["population_workbook"],
        ifr=LIFE_EXPECTANCY_INPUTS["wpp_five_year_ifr"],
        config=LIFE_EXPECTANCY_CONFIG,
        script=LIFE_EXPECTANCY_SCRIPT,
    output:
        country_age=LIFE_EXPECTANCY_OUTPUTS["country_age_life_expectancy"],
        wpp_age=LIFE_EXPECTANCY_OUTPUTS["wpp_age_yll_weights"],
        model_age=LIFE_EXPECTANCY_OUTPUTS["model_age_yll_weights"],
        metadata=LIFE_EXPECTANCY_OUTPUTS["metadata"],
    log:
        "data_pipeline/logs/build_life_expectancy_yll.log"
    run:
        Path(log[0]).parent.mkdir(parents=True, exist_ok=True)
        command = [ANALYSIS_PYTHON, "-m", "data_pipeline.preprocessing.build_life_expectancy_yll", "--config", input.config, "--overwrite"]
        with open(log[0], "w", encoding="utf-8") as handle:
            subprocess.run(command, check=True, stdout=handle, stderr=subprocess.STDOUT, text=True)


rule validate_life_expectancy_yll:
    input:
        country_age=LIFE_EXPECTANCY_OUTPUTS["country_age_life_expectancy"],
        wpp_age=LIFE_EXPECTANCY_OUTPUTS["wpp_age_yll_weights"],
        model_age=LIFE_EXPECTANCY_OUTPUTS["model_age_yll_weights"],
        metadata=LIFE_EXPECTANCY_OUTPUTS["metadata"],
        validator=LIFE_EXPECTANCY_VALIDATOR,
    output:
        LIFE_EXPECTANCY_OUTPUTS["validation"]
    log:
        "data_pipeline/logs/validate_life_expectancy_yll.log"
    shell:
        '"{ANALYSIS_PYTHON}" "{input.validator}" --country-age-life-expectancy "{input.country_age}" --wpp-age-yll-weights "{input.wpp_age}" --model-age-yll-weights "{input.model_age}" --metadata "{input.metadata}" --output "{output}" > "{log}" 2>&1'

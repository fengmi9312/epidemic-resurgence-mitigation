configfile: "config/project.yaml"
configfile: "config/preprocessing/age_region_mixing_inputs.yaml"
configfile: "config/preprocessing/infection_fatality_rate.yaml"
configfile: "config/preprocessing/life_expectancy.yaml"

ANALYSIS_PYTHON = config["runtime"]["analysis_python"]


rule all:
    input:
        config["age_region_preprocessing"]["outputs"]["complete_validation"],
        config["age_region_preprocessing"]["outputs"]["smoke_validation"],
        config["infection_fatality_rate_preprocessing"]["outputs"]["validation"],
        config["life_expectancy_preprocessing"]["outputs"]["validation"],


include: "workflow/rules/data.smk"

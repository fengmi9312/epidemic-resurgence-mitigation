configfile: "config/project.yaml"
configfile: "config/preprocessing/spatial_mixing_inputs.yaml"
configfile: "config/preprocessing/province_spatial_mixing_inputs.yaml"
configfile: "config/preprocessing/age_region_mixing_inputs.yaml"

ANALYSIS_PYTHON = config["runtime"]["analysis_python"]


rule all:
    input:
        config["preprocessing"]["outputs"]["complete_validation"],
        config["preprocessing"]["outputs"]["smoke_validation"],
        config["province_preprocessing"]["outputs"]["complete_validation"],
        config["province_preprocessing"]["outputs"]["smoke_validation"],
        config["age_region_preprocessing"]["outputs"]["complete_validation"],
        config["age_region_preprocessing"]["outputs"]["smoke_validation"],


include: "workflow/rules/data.smk"

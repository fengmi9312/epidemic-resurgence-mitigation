"""Historical dynamics plots retain their frozen provenance and integrity gates."""
import hashlib
import json

import pytest

from analysis_pipeline.scripts import plot_age_contact_scale_dynamics as plotting


def digest(value):
    return hashlib.sha256(json.dumps(value,sort_keys=True,separators=(",",":"),allow_nan=False).encode()).hexdigest()


@pytest.fixture
def saved_grid(tmp_path,monkeypatch):
    identity={"schema_version":"1.0","study":"age_contact_scale_rebound","version":"dynamics_v1"}
    manifest={**identity,"sources":{"historical_source.py":"original-source-hash"}}
    manifest["sha256"]=digest(manifest)
    csv_path=tmp_path/"final_state_grid.csv"
    csv_path.write_text("value\n"+"1\n"*10201,encoding="utf-8")
    csv_hash=hashlib.sha256(csv_path.read_bytes()).hexdigest()
    metadata={**identity,"status":"complete","rows":10201,"manifest":manifest,"manifest_sha256":manifest["sha256"],"csv_sha256":csv_hash}
    metadata_path=tmp_path/"metadata.json"
    metadata_path.write_text(json.dumps(metadata),encoding="utf-8")
    receipt={**identity,"status":"valid","error_count":0,"rows":10201,"manifest_sha256":manifest["sha256"],"csv_sha256":csv_hash,"metadata_sha256":hashlib.sha256(metadata_path.read_bytes()).hexdigest()}
    (tmp_path/"validation.json").write_text(json.dumps(receipt),encoding="utf-8")
    calls=[]
    monkeypatch.setattr(plotting,"OUTPUT_ROOT",tmp_path)
    monkeypatch.setattr(plotting,"validate_aggregate",lambda m,check_only:calls.append((m,check_only)))
    return tmp_path,manifest,calls


def test_plot_uses_the_validated_historical_manifest(saved_grid):
    _,manifest,calls=saved_grid
    result=plotting._read_validated_grid()
    assert len(result)==10201
    assert calls==[(manifest,True)]


def test_changed_csv_is_rejected_before_rendering(saved_grid):
    folder,_,calls=saved_grid
    (folder/"final_state_grid.csv").write_text("value\n"+"2\n"*10201,encoding="utf-8")
    with pytest.raises(ValueError,match="hard gate"):
        plotting._read_validated_grid()
    assert not calls


def test_modified_manifest_is_rejected_even_if_metadata_hash_is_updated(saved_grid):
    folder,_,calls=saved_grid
    path=folder/"metadata.json"
    metadata=json.loads(path.read_text())
    metadata["manifest"]["sources"]["historical_source.py"]="changed"
    path.write_text(json.dumps(metadata),encoding="utf-8")
    receipt_path=folder/"validation.json"
    receipt=json.loads(receipt_path.read_text()); receipt["metadata_sha256"]=hashlib.sha256(path.read_bytes()).hexdigest()
    receipt_path.write_text(json.dumps(receipt),encoding="utf-8")
    with pytest.raises(ValueError,match="manifest checksum"):
        plotting._read_validated_grid()
    assert not calls


def test_wrong_dataset_identity_is_rejected(saved_grid):
    folder,_,calls=saved_grid
    path=folder/"metadata.json"
    metadata=json.loads(path.read_text()); metadata["study"]="another_study"
    path.write_text(json.dumps(metadata),encoding="utf-8")
    with pytest.raises(ValueError,match="dataset identity"):
        plotting._read_validated_grid()
    assert not calls

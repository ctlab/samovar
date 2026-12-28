import json

import pandas as pd
import pytest

from samovar.regeneration_chain import RegenerationChain
from samovar.reprofilers import run_reprofiler, apply_saved_reprofiler
from samovar.reprofiling import predict_taxid


def training():
    reads = []
    for z, requested, n in [(562, 561, 8), (4932, 4932, 2)]:
        for i in range(10):
            read = f"requested:{requested}|taxid:{z}_{i}"
            call = 562 if i < n else 4932
            reads.append(dict(seq=read, sample="train", read_id=read, library_id="short",
                              true=z, taxID_a=call, taxID_b=call, taxID_a_confidence=.7))
    plan = dict(schema_version=1, mode="direct", configuration={"seed": 42},
                source_tools=[dict(run_name="a", db_path="first"), dict(run_name="b", db_path="other")],
                communities=[dict(sample_id="train", source_tool="a", libraries=[
                    dict(library_id="short", technology="illumina", layout="pe")])],
                references={"561": dict(actual_taxid=562, fasta_sha256="a"*64),
                            "4932": dict(actual_taxid=4932, fasta_sha256="b"*64)})
    return pd.DataFrame(reads), plan


def test_chain_joint_posterior_and_independent_selection_events(tmp_path):
    train, plan = training()
    calls = [562, 562, 562, 4932]
    initial = pd.DataFrame(dict(seq=list("abcd"), sample="holdout", library_id="short", read_type="illumina",
                                taxID_a=calls, taxID_b=calls, true=[4932]*4))
    initial.attrs["source_tools"] = plan["source_tools"]
    result = run_reprofiler("regeneration_chain", regenerated=train, initial={"holdout": initial},
                            config={"regeneration_plan": plan, "feature_importance": "none",
                                    "features_df": initial[["seq"]].assign(length=150)},
                            output_dir=tmp_path / "fit")
    assert result.model.columns == ("taxID_a", "taxID_b")
    evidence = result.model.correspondence["561"]
    assert evidence["actual_taxid"] == 562 and evidence["selections"] == 1
    assert (evidence["identity_alpha"], evidence["identity_beta"]) == (1, 2)
    pred = next(iter(result.tables.values()))
    assert pred.taxid_SAMOVAR.tolist() == calls
    assert json.loads(pred.SAMOVAR_posterior[0]) == {"562": .75, "4932": .25}
    assert json.loads(pred.SAMOVAR_emission_variance[0])["562"] == pytest.approx(27/(144*13))
    assert pred.taxid_SAMOVAR_confidence.tolist() == [.75]*4
    profile = pd.read_csv(tmp_path / "fit/chain/profile.tsv", sep="\t").set_index("taxid")
    assert profile.loc[562, "expected_fragments"] == 2.5
    assert profile.loc[4932, "called_fragments"] == 1
    src = tmp_path / "input"
    src.mkdir()
    cfg = tmp_path / ".log/configs/config_init.yaml"
    cfg.parent.mkdir(parents=True)
    cfg.write_text(json.dumps({"run_config": plan["source_tools"]}))
    initial.iloc[::-1, ::-1].drop(columns="true").to_csv(src / "holdout.annotation.csv", index=False)
    apply_saved_reprofiler(model_path=tmp_path / "fit/trained_model.joblib", initial_dir=src,
                           output_dir=tmp_path / "apply")
    saved = pd.read_csv(tmp_path / "apply/holdout_reprofiled.csv")
    assert saved.taxid_SAMOVAR.tolist() == calls[::-1]
    assert (tmp_path / "apply/chain/profile.tsv").read_bytes() == (tmp_path / "fit/chain/profile.tsv").read_bytes()
    model = RegenerationChain.fit(train.iloc[::-1], plan, minimum=.8)
    denied = predict_taxid(initial.assign(true=562), model)
    assert denied.taxid_SAMOVAR.eq(0).all() and denied.taxid_SAMOVAR_abstain_reason.eq("low_posterior").all()
    assert denied.SAMOVAR_posterior.tolist() == pred.SAMOVAR_posterior.tolist()


def test_chain_abstains_outside_support_and_rejects_bad_lineage():
    train, plan = training()
    model = RegenerationChain.fit(train, plan)
    held = pd.DataFrame(dict(taxID_a=[None, 0, 9606, 562], taxID_b=[562, 0, 9606, 562],
                             library_id=["short", "short", "short", "other"]))
    held["read_type"] = "illumina"
    held.attrs["source_tools"] = plan["source_tools"]
    pred = predict_taxid(held, model)
    assert pred.taxid_SAMOVAR_abstain_reason.tolist() == [
        "missing_output", "unclassified", "unsupported_pattern", "unsupported_context"]
    assert pred.taxid_SAMOVAR.eq(0).all() and pred.taxid_SAMOVAR_confidence.isna().all()
    with pytest.raises(ValueError, match="Repeated"):
        RegenerationChain.fit(pd.concat([train, train]), plan)
    with pytest.raises(ValueError, match="disagree"):
        RegenerationChain.fit(train.assign(true=561), plan)


def test_chain_rejects_context_drift_and_preserves_simulated_template():
    train, plan = training()
    plan["references"]["561"]["ani"] = {"simulated_fasta_sha256": "c" * 64}
    model = RegenerationChain.fit(train, plan)
    assert model.correspondence["561"]["reference"]["ani"]["simulated_fasta_sha256"] == "c" * 64
    frame = train.iloc[:1].assign(read_type="illumina")
    assert predict_taxid(frame, model).taxid_SAMOVAR.iloc[0] == 0
    frame.attrs["source_tools"] = plan["source_tools"]
    assert predict_taxid(frame, model).taxid_SAMOVAR.iloc[0] == 562
    for field in ("library_id", "read_type"):
        assert predict_taxid(frame.drop(columns=field), model).taxid_SAMOVAR.iloc[0] == 0
    plan["source_tools"][0]["db_path"] = "different"
    assert predict_taxid(frame, model).taxid_SAMOVAR.iloc[0] == 0
    from copy import deepcopy
    other = deepcopy(plan["communities"][0])
    other["sample_id"] = "different"
    other["libraries"][0]["read_length"] = 250
    plan["communities"].append(other)
    train.loc[0, "sample"] = "different"
    with pytest.raises(ValueError, match="one supported"):
        RegenerationChain.fit(train, plan)

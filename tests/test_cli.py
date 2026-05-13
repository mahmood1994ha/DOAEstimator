import json

from doa_estimator.cli import main


def test_static_demo_cli_emits_json(capsys) -> None:
    exit_code = main(["static-demo", "--angles", "-15", "20"])
    assert exit_code == 0
    payload = json.loads(capsys.readouterr().out)
    assert set(payload) == {"bartlett", "capon", "music"}
    assert payload["music"]["estimated_angles_degrees"] == [-15.0, 20.0]


def test_dynamic_demo_cli_emits_json(capsys) -> None:
    exit_code = main(["dynamic-demo"])
    assert exit_code == 0
    payload = json.loads(capsys.readouterr().out)
    assert len(payload) == 3
    assert set(payload[0]) == {"bartlett", "capon", "music"}

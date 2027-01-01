"""fetch_keio.py pide timeout al descargar el dataset de Keio."""
from unittest.mock import patch

import pandas as pd
import pytest

import benchmark.fetch_keio as fetch_module


def test_fetch_keio_usa_timeout():
    llamada = {}

    def fake_get(url, **kwargs):
        llamada["kwargs"] = kwargs

        class R:
            status_code = 200
            text = "gene,essential\nb1234,1\n"

            def raise_for_status(self):
                pass

        return R()

    with patch.object(fetch_module.requests, "get", side_effect=fake_get), patch.object(
        pd, "read_csv", return_value=type("DF", (), {"to_csv": lambda self, *a, **k: None, "__len__": lambda self: 1, "columns": ["gene", "essential"]})()
    ):
        fetch_module.main()

    assert "timeout" in llamada["kwargs"], "requests.get no recibio timeout"
    assert llamada["kwargs"]["timeout"] == 30

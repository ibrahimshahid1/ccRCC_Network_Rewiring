"""Scientific input, prediction, augmentation and trusted-checkpoint contracts."""
import hashlib
import io
import json
import pickle

import numpy as np
from PIL import Image
import pytest
import torch
from torch import nn

from hne_pipeline import renal_texture_model as ctm


class CornerModel(nn.Module):
    def forward(self, x):
        out = torch.zeros((len(x), 6), device=x.device)
        out[:, 2] = x[:, 0, 0, 0] * 6
        out[:, 3] = x[:, 0, -1, -1] * 6
        return out


class ConstantModel(nn.Module):
    def __init__(self, logits):
        super().__init__()
        self.register_buffer("values", torch.tensor(logits, dtype=torch.float32))

    def forward(self, x):
        return self.values[None].expand(len(x), -1)


def wrapped(model):
    return ctm.RenalTextureModel(model, torch.device("cpu"), {})


def test_native_rgb_scaling_has_no_resize_or_channel_normalization():
    class PixelProbe(nn.Module):
        def forward(self, x):
            assert x.dtype == torch.float32
            assert x.shape[1:] == (3, 256, 256)
            return torch.cat([x[:, :, 0, 0], torch.zeros((len(x), 3))], 1)

    tiles = np.zeros((1, 256, 256, 3), np.uint8)
    tiles[:] = (255, 128, 0)
    result = wrapped(PixelProbe()).predict_tiles(tiles, tta=False)
    np.testing.assert_allclose(result["logits"], [[1, 128 / 255, 0, 0, 0, 0]], atol=1e-7)
    assert result["tta_probabilities"].shape == (1, 1, 6)


def test_raw_normal_prediction_is_not_reassigned_using_author_cancer_bias():
    # Author postprocessing would favor cancer for this <2 top-two margin.
    result = wrapped(ConstantModel([0, 0, 1, 2, 0, 0])).predict_tiles(
        np.zeros((2, 256, 256, 3), np.uint8))
    assert ctm.CLASS_TO_INDEX == {"empty": 0, "blood": 1, "cancer": 2,
                                  "normal": 3, "stroma": 4, "other": 5}
    np.testing.assert_array_equal(result["predicted_class"], [3, 3])
    np.testing.assert_array_equal(result["tta_predicted_class"], [3, 3])
    np.testing.assert_allclose(result["tta_vote_disagreement"], 0)
    np.testing.assert_allclose(result["tta_js_disagreement"], 0, atol=1e-6)


def test_flip_disagreement_matches_explicit_four_view_probability_calculation():
    tiles = np.zeros((3, 256, 256, 3), np.uint8)
    tiles[:, 0, 0, 0] = 255
    result = wrapped(CornerModel()).predict_tiles(tiles, batch_size=2, tta=True)
    expected_logits = np.zeros((4, 6))
    expected_logits[0, 2] = 6
    expected_logits[3, 3] = 6
    exponential = np.exp(expected_logits)
    expected = exponential / exponential.sum(-1, keepdims=True)
    mean = expected.mean(0)
    entropy = -(mean * np.log(mean)).sum()
    expected_entropy = -(expected * np.log(expected)).sum(-1).mean()
    np.testing.assert_allclose(result["tta_probabilities"], np.broadcast_to(expected, (3, 4, 6)), atol=1e-7)
    np.testing.assert_allclose(result["tta_predictive_entropy"], entropy, atol=1e-6)
    np.testing.assert_allclose(result["tta_expected_entropy"], expected_entropy, atol=1e-6)
    np.testing.assert_allclose(result["tta_js_disagreement"], entropy - expected_entropy, atol=1e-6)
    np.testing.assert_allclose(result["tta_vote_disagreement"], 0.5)
    np.testing.assert_array_equal(result["predicted_class"], [2, 2, 2])
    np.testing.assert_allclose(result["probabilities"], np.broadcast_to(expected[0], (3, 6)), atol=1e-7)
    # Changing chunk boundaries must not change tile identities or scores.
    other = wrapped(CornerModel()).predict_tiles(tiles, batch_size=1)
    for key in result:
        np.testing.assert_allclose(result[key], other[key], atol=1e-7)


@pytest.mark.parametrize("tiles", [
    np.zeros((1, 256, 256, 3), np.float32),
    np.zeros((1, 224, 224, 3), np.uint8),
    np.zeros((1, 256, 256, 4), np.uint8),
    np.zeros((256, 256, 3), np.uint8),
    [Image.new("RGBA", (256, 256))],
])
def test_ambiguous_input_is_rejected(tiles):
    with pytest.raises(ValueError, match="RGB|256"):
        wrapped(CornerModel()).predict_tiles(tiles)


def test_invalid_logits_and_invalid_batch_size_are_rejected():
    with pytest.raises(ValueError, match="finite logits"):
        wrapped(ConstantModel([float("nan"), 0, 0, 0, 0, 0])).predict_tiles(
            np.zeros((1, 256, 256, 3), np.uint8))
    for size in (0, -1, True, 1.5):
        with pytest.raises(ValueError, match="positive integer"):
            wrapped(CornerModel()).predict_tiles([], batch_size=size)


def test_empty_frame_stays_empty_and_pil_rgb_is_accepted():
    result = wrapped(CornerModel()).predict_tiles([])
    assert result["logits"].shape == (0, 6)
    assert result["tta_probabilities"].shape == (0, 4, 6)
    assert all(len(values) == 0 for values in result.values())
    assert wrapped(CornerModel()).predict_tiles([Image.new("RGB", (256, 256))])["logits"].shape == (1, 6)


def test_weight_verification_rejects_same_size_corruption(tmp_path, monkeypatch):
    content = b"known checkpoint bytes"
    monkeypatch.setattr(ctm, "CHECKPOINT_BYTES", len(content))
    monkeypatch.setattr(ctm, "CHECKPOINT_MD5", hashlib.md5(content).hexdigest())
    path = tmp_path / "weights.pth"
    path.write_bytes(content)
    assert ctm.verify_checkpoint(path)["checkpoint_sha256"] == hashlib.sha256(content).hexdigest()
    path.write_bytes(b"x" * len(content))
    with pytest.raises(ValueError, match="size/MD5 mismatch"):
        ctm.verify_checkpoint(path)


def test_download_verifies_before_installation_and_removes_bad_transfer(tmp_path, monkeypatch):
    content = b"valid tensor checkpoint placeholder"
    monkeypatch.setattr(ctm, "CHECKPOINT_BYTES", len(content))
    monkeypatch.setattr(ctm, "CHECKPOINT_MD5", hashlib.md5(content).hexdigest())
    monkeypatch.setattr(ctm.urllib.request, "urlopen", lambda *args, **kwargs: io.BytesIO(content[:-1]))
    path = tmp_path / "ctm.pth"
    with pytest.raises(ValueError, match="size/MD5 mismatch"):
        ctm.download_checkpoint(path)
    assert not path.exists()
    assert list(tmp_path.iterdir()) == []
    monkeypatch.setattr(ctm.urllib.request, "urlopen", lambda *args, **kwargs: io.BytesIO(content))
    receipt = ctm.download_checkpoint(path)
    assert receipt["provider_size_md5_verified"] is True
    assert path.read_bytes() == content
    assert json.loads(path.with_suffix(".pth.receipt.json").read_text())["checkpoint_sha256"] == hashlib.sha256(content).hexdigest()
    assert ctm.download_checkpoint(path)["downloaded_this_call"] is False


def test_loading_never_falls_back_to_arbitrary_pickle(tmp_path, monkeypatch):
    path = tmp_path / "unsafe.pth"
    path.write_bytes(b"fixture")
    monkeypatch.setattr(ctm, "verify_checkpoint", lambda path: {})
    calls = []

    def reject(path, **kwargs):
        calls.append(kwargs)
        raise pickle.UnpicklingError("fixture simulates unsupported global")

    monkeypatch.setattr(ctm.torch, "load", reject)
    with pytest.raises(RuntimeError, match="unsafe pickle fallback is disabled"):
        ctm.load_texture_model(path)
    assert calls == [{"map_location": "cpu", "weights_only": True}]


def test_state_dictionary_must_match_all_architecture_keys(tmp_path, monkeypatch):
    path = tmp_path / "fixture.pth"
    path.write_bytes(b"fixture")
    monkeypatch.setattr(ctm, "verify_checkpoint", lambda path: {})
    monkeypatch.setattr(ctm.torch, "load", lambda *args, **kwargs: {"fc.weight": torch.zeros(6, 512)})
    with pytest.raises(RuntimeError, match="Missing key|Unexpected key"):
        ctm.load_texture_model(path)


@pytest.mark.skipif(not ctm.default_checkpoint_path().exists(), reason="Official weights are local-only; tests never download")
def test_official_checkpoint_strict_safe_load_and_finite_forward():
    old_threads = torch.get_num_threads()
    try:
        torch.set_num_threads(1)
        loaded = ctm.load_texture_model(device="cpu")
        result = loaded.predict_tiles(np.zeros((1, 256, 256, 3), np.uint8), tta=False)
        assert np.isfinite(result["logits"]).all()
        np.testing.assert_allclose(result["probabilities"].sum(1), 1, atol=1e-6)
        assert loaded.provenance["provider_size_md5_verified"] is True
        assert loaded.provenance["safe_weights_only_loading"] is True
        assert loaded.provenance["authors_cancer_bias_postprocessing_applied"] is False
        assert len(loaded.provenance["checkpoint_sha256"]) == 64
    finally:
        torch.set_num_threads(old_threads)

import unittest
from unittest import mock

from streams.vision import imagenet_dino as dn, phikon as ph


class DinoTest(unittest.TestCase):
    def test_same_transform_as_phikon_and_distinct_weights(self):
        a, b = dn.make_spec(), ph.make_spec()
        self.assertEqual((a.transform.digest(), a.pooling, a.dim), (b.transform.digest(), b.pooling, b.dim))
        self.assertNotEqual((a.name, a.weight_sha256), (b.name, b.weight_sha256))

    def test_wrong_weights_refused(self):
        with mock.patch.object(dn.ex, "file_sha256", return_value="0" * 64):
            with self.assertRaises(ph.PinMismatch):
                dn.verify_dir()

    def test_clean_state_keeps_everything_but_the_pooler(self):
        self.assertEqual(dn.clean_state({"vit.a": 1, "b": 2, "pooler.dense.weight": 3}), {"a": 1, "b": 2})

    def test_attention_and_mlp_outputs_are_not_swapped(self):
        got = dn.clean_state({"encoder.layer.3.attention.output.dense.bias": 1, "encoder.layer.3.output.dense.bias": 2,
                              "encoder.layer.3.intermediate.dense.bias": 3})
        self.assertEqual(got, {"layers.3.attention.o_proj.bias": 1, "layers.3.mlp.fc2.bias": 2, "layers.3.mlp.fc1.bias": 3})


if __name__ == "__main__":
    unittest.main()

from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import Mock

import numpy as np

from .cache import EmbeddingCache
from phase2.production.features.extractor import DeterministicMockEncoder
from .stream import cached_batches


class StreamTest(TestCase):
    def test_resume_and_correction(self):
        with TemporaryDirectory() as root:
            cache = EmbeddingCache(root)
            enc = DeterministicMockEncoder()
            enc.encode_batch = Mock(wraps=enc.encode_batch)
            images = np.zeros((3, 256, 256, 3), dtype=np.uint8)

            def read(ids):
                return ids, images[list(map(int, ids))]

            def run(ids=("0","1","2"), reader=read):
                return cached_batches(ids, reader, enc, cache, batch_size=2,
                                      strategy="center_crop_224", inference_config={"dtype":"fp32"})

            next(run())
            before = list(run())
            self.assertEqual(enc.encode_batch.call_count, 2)
            images[2] = 255
            after = list(run())
            self.assertEqual(enc.encode_batch.call_count, 3)
            np.testing.assert_array_equal(before[0][1], after[0][1])
            self.assertFalse(np.array_equal(before[1][1], after[1][1]))
            with self.assertRaises(ValueError):
                list(run(("0","1","0")))
            with self.assertRaises(ValueError):
                list(run(reader=lambda ids: (ids[::-1], images[:2])))

"""Stream RGB batches through the frozen encoder. Resume at batch boundaries."""
from hashlib import sha256

import numpy as np

from .cache import config_digest, make_cache_key, validate_embeddings
from phase2.production.features.extractor import preprocess_tiles


def cached_batches(tile_ids, read_tiles, encoder, cache, *, batch_size, strategy, inference_config):
    """Yield ordered (IDs, features). Include precision and runtime in inference_config.

    read_tiles(ids) must return (returned_ids, RGB_array) in the requested order.
    Read images on resume to detect corrections under unchanged IDs.
    """
    if type(batch_size) is not int or batch_size < 1:
        raise ValueError("Invalid batch size")
    if isinstance(tile_ids, str):
        raise ValueError("Expected a sequence of tile IDs")
    ids = tuple(tile_ids)
    model = config_digest(dict(encoder=encoder.encoder_id, checkpoint=encoder.checkpoint_sha256,
                               width=encoder.embed_dim, inference=inference_config))
    # Validate the entire list before computing anything, including cross-batch duplicates.
    make_cache_key(ids, encoder_digest=model, preprocessing_digest=config_digest(strategy))
    for start in range(0, len(ids), batch_size):
        batch = ids[start:start + batch_size]
        returned, rgb = read_tiles(batch)
        if isinstance(returned, str) or tuple(returned) != batch:
            raise ValueError("Image row order mismatch")
        pixels, _ = preprocess_tiles(rgb, strategy)
        if len(pixels) != len(batch):
            raise ValueError("Image count mismatch")
        digest = sha256(np.ascontiguousarray(pixels).view(np.uint8)).hexdigest()
        key = make_cache_key(batch, encoder_digest=model,
                             preprocessing_digest=config_digest([strategy, digest]))

        def compute(_ids):
            values = validate_embeddings(encoder.encode_batch(pixels), len(batch))
            if values.shape[1] != encoder.embed_dim:
                raise ValueError("Encoder width mismatch")
            return values

        features = cache.get_or_compute(key, compute)
        if features.shape[1] != encoder.embed_dim:
            raise ValueError("Cached width mismatch")
        yield batch, features

import numpy as np
import h5py as h5
from typing import Optional, Union, Any

INT_PREFIX = "packed_int_"
FLOAT_PREFIX = "packed_float_"
TUPLE_PREFIX = "packed_tuple_"


def pack_key(k):
    if isinstance(k, int) or isinstance(k, np.int64):  # type:ignore
        return "%s%i" % (INT_PREFIX, k)
    elif isinstance(k, float):
        return "%s%f" % (FLOAT_PREFIX, k)
    elif isinstance(k, tuple):
        packed = map(pack_key, k)
        return "%s(%s)" % (TUPLE_PREFIX, ",".join(packed))
    else:
        return k


def unpack_key(k):
    if isinstance(k, str):
        if k.startswith(INT_PREFIX):
            return int(k[len(INT_PREFIX) :])
        if k.startswith(FLOAT_PREFIX):
            return float(k[len(FLOAT_PREFIX) :])
        if k.startswith(TUPLE_PREFIX):
            stripped = k[len(TUPLE_PREFIX) + 1 : -1]
            return tuple(map(unpack_key, stripped.split(",")))
        return k
    else:
        return k


def pack_dataset(
    h5_file: Union[h5.File, h5.Group],
    data_dict: dict[Any, Any],
    compression: Optional[str] = None,
):
    """Takes data organized in a python dict, and stores it in the given hdf5
    with the same structure. Keys are converted to strings to comply to hdf5
    group naming convention. In `unpack_hdf`, if the key is prefixed as a packed
    number, it will be converted back from string."""

    def rec(data, grp):
        for k, v in data.items():
            k = pack_key(k)

            if type(v) is dict:
                if k in grp:
                    rec(v, grp[k])
                else:
                    rec(v, grp.create_group(k))
            elif isinstance(v, (float, int, str, np.integer)):  # type: ignore
                try:
                    grp.create_dataset(k, data=v)  # can't compress scalars
                except TypeError as e:
                    print("Failed dataset creation on...")
                    print("key:", k)
                    print("value:", v)
                    raise e
            elif v is not None:
                try:
                    grp.create_dataset(k, data=v, compression=compression)
                except TypeError as e:
                    print("Failed dataset creation on...")
                    print("key:", k)
                    print("value:", v)
                    raise e

    rec(data_dict, h5_file)


def unpack_hdf(h5_group, decode_bytes=True):
    """Unpack an hdf5 of nested Groups (and Datasets) to dict."""
    d = {}
    items = [list(h5_group.items())]
    grps = [d]
    while True:
        if len(items) > 0 and len(items[-1]) > 0:
            k, v = items[-1].pop()
            k = unpack_key(k)
            if type(v) is h5.Dataset:
                grps[-1][k] = v[()]
                if decode_bytes and type(grps[-1][k]) is bytes:
                    grps[-1][k] = grps[-1][k].decode()
            else:
                grps[-1][k] = {}
                grps.append(grps[-1][k])
                items.append(list(v.items()))
        elif len(items) > 0:
            items.pop()
            grps.pop()
        else:
            break
    return d

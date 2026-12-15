"""Bindings to the batched all-node research kernel."""

import ctypes as ct
from dataclasses import dataclass

import numpy as np
from an_reference import models, policies


class Input(ct.Structure):
    _fields_ = (
        [
            (s, ct.c_int)
            for s in ["nodes", "events", "model", "policy", "samples", "block"]
        ]
        + [(s, ct.c_double) for s in ["g", "l", "mu", "tolerance"]]
        + [
            (s, ct.c_void_p)
            for s in [
                "site",
                "offset",
                "child",
                "parent",
                "moff",
                "mutation",
                "probe",
                "state",
                "ancestral",
                "is_sample",
                "query",
                "x",
                "time",
                "output",
                "stats",
                "posterior",
            ]
        ]
    )


@dataclass
class Result:
    prediction: np.ndarray
    stats: np.ndarray | None
    posterior: np.ndarray | None
    flow: np.ndarray | None = None


def integer(x):
    return np.ascontiguousarray(x, dtype="i4")


class Kernel:
    def __init__(
        self,
        ts,
        coordinates,
        alleles=None,
        library="work/allnodes/kernel.so",
        lanes=4,
        compact=False,
    ):
        self.lib = ct.CDLL(str(library))
        if self.lib.batch_lanes() != lanes:
            raise ValueError("compiled batch width differs from requested lanes")
        if not ts.num_sites:
            raise ValueError("at least one site required")
        self.lib.smooth.argtypes = [ct.POINTER(Input)]
        self.lanes = lanes
        self.original_n = ts.num_nodes
        self.m = ts.num_sites
        self.order = np.argsort(ts.nodes_time, kind="stable")
        if compact:
            # Drop only IDs absent throughout the interval. Keep the original
            # identity for every active node, including re-entering donors.
            used = np.zeros(ts.num_nodes, dtype=bool)
            used[ts.edges_parent] = True
            used[ts.edges_child] = True
            self.order = self.order[used[self.order]]
        self.n = len(self.order)
        rank = np.full(ts.num_nodes, -1, dtype="i4")
        rank[self.order] = np.arange(self.n)
        self.time = np.ascontiguousarray(ts.nodes_time[self.order], dtype="f8")
        self.is_sample = (ts.nodes_flags[self.order] & 1).astype("i1")
        pos = ts.sites_position
        bp = ts.breakpoints(as_array=True)
        points = np.union1d(pos, bp[(pos[0] < bp) & (bp <= pos[-1])])
        self.x = np.ascontiguousarray(coordinates(points), dtype="f8")
        assert self.x.shape == points.shape and np.all(np.diff(self.x) >= 0)
        self.site = np.full(len(points), -1, dtype="i4")
        self.site[np.searchsorted(points, pos)] = np.arange(len(pos))
        ins = ts.indexes_edge_insertion_order
        rem = ts.indexes_edge_removal_order
        ins = ins[(ts.edges_left[ins] <= pos[-1]) & (ts.edges_right[ins] > pos[0])]
        rem = rem[(ts.edges_right[rem] <= pos[-1]) & (ts.edges_right[rem] > pos[0])]
        start = np.searchsorted(ts.edges_left[ins], points, side="right")
        end = np.searchsorted(ts.edges_right[rem], points, side="right")
        self.offset = integer(np.r_[0, start + end])
        self.child = np.empty(len(ins) + len(rem), dtype="i4")
        self.parent = np.empty_like(self.child)
        # Interleave removals before insertions at coincident breakpoints.
        for events, at, remove in [
            (rem, ts.edges_right, True),
            (ins, ts.edges_left, False),
        ]:
            k = np.searchsorted(points, at[events])
            shift = np.r_[0, start[:-1]][k] if remove else end[k]
            loc = np.arange(len(k)) + shift
            self.child[loc] = rank[ts.edges_child[events]]
            p = rank[ts.edges_parent[events]]
            self.parent[loc] = ~p if remove else p
        self.moff = integer(np.searchsorted(ts.mutations_site, np.arange(self.m + 1)))
        self.mutation = rank[ts.mutations_node]
        assert np.all(self.mutation >= 0)
        if alleles is None:
            self.ancestral = np.array(
                [int(s.ancestral_state) for s in ts.sites()], dtype="i1"
            )
            self.state = np.array(
                [int(m.derived_state) for m in ts.mutations()], dtype="i1"
            )
        else:
            assert alleles.shape == (ts.num_sites, 2)

            def encode(raw, rows):
                assert len(raw) == len(rows)
                labels = raw.view("S1").astype("U1")
                assert np.all((labels == rows[:, 0]) | (labels == rows[:, 1]))
                return (labels == rows[:, 1]).astype("i1")

            self.ancestral = encode(ts.tables.sites.ancestral_state, alleles)
            self.state = encode(
                ts.tables.mutations.derived_state, alleles[ts.mutations_site]
            )
        assert self.mutation.dtype == np.int32 and self.mutation.flags.c_contiguous
        assert (
            np.isin(self.state, [0, 1]).all() and np.isin(self.ancestral, [0, 1]).all()
        )

    def run(
        self,
        h,
        model,
        policy,
        g,
        l,
        mu,
        samples=False,
        block=None,
        statistics=False,
        sites=(),
        tolerance=1e-14,
        tiled=False,
        discrete=False,
    ):
        h = np.asarray(h)
        assert h.ndim == 2 and h.shape[1] == self.m and 0 < len(h) <= self.lanes
        assert g >= 0 and l >= 0 and 0 <= mu <= 1 and tolerance > 0
        block = block or int(np.ceil(np.sqrt(len(self.x))))
        assert block > 0
        a = Input(
            self.n,
            len(self.x),
            models.index(model),
            policies.index(policy),
            samples,
            block,
            g,
            l,
            mu,
            tolerance,
        )
        query = np.full((self.m, self.lanes), -1, dtype="i1")
        query[:, : len(h)] = h.T
        output = np.empty(query.shape)
        extra = {"query": query, "output": output}
        if statistics:
            extra["stats"] = np.empty((self.m, 9, self.lanes))
        if len(sites):
            probe = np.full(self.m, -1, dtype="i4")
            probe[list(sites)] = np.arange(len(sites))
            extra.update(
                probe=probe, posterior=np.zeros((len(sites), self.n, self.lanes))
            )
        for key, dtype in a._fields_:
            if dtype is ct.c_void_p:
                arr = extra.get(key, getattr(self, key, None))
                if arr is not None:
                    assert arr.flags.c_contiguous
                    setattr(a, key, arr.ctypes.data)
        flow = None
        if discrete and tiled:
            assert (
                model == "global"
                and policy == "global"
                and not samples
                and not statistics
                and not len(sites)
            )
            a.model = len(models)  # CONSERVING follows continuous models
            err = self.lib.tiled(ct.byref(a))
        elif discrete:
            assert (
                model == "global" and policy != "lineage" and not samples and not tiled
            )
            flow = np.zeros((self.m, 5, self.lanes))
            err = self.lib.discrete(ct.byref(a), ct.c_void_p(flow.ctypes.data))
        elif tiled:
            assert not samples and not statistics and not len(sites)
            err = self.lib.tiled(ct.byref(a))
        else:
            err = self.lib.smooth(ct.byref(a))
        if err == 1:
            raise MemoryError()
        if err or not np.isfinite(output).all():
            raise ValueError("impossible match or nonfinite result")
        posterior = None
        if len(sites):
            posterior = np.zeros((len(h), self.original_n, len(sites)))
            posterior[:, self.order, :] = extra["posterior"].T[: len(h)]
        return Result(
            output.T[: len(h)].copy(),
            extra["stats"].T[: len(h)].copy() if statistics else None,
            posterior,
            flow.T[: len(h)].copy() if flow is not None else None,
        )

# Improvement variants of src/nosimd.rs veb_order, each applied on top of 475a7ca.
# Usage: python3 variants.py FILE NAME   NAME = fused | holdone | nopreorder | hybrid | orderlist | hybrid-orderlist
import sys
p, name = sys.argv[1], sys.argv[2]
s = open(p).read()
def rep(a, b):
    global s
    if s.count(a) != 1:
        raise SystemExit(f"{name}: anchor found {s.count(a)} times: {a[:80]!r}")
    s = s.replace(a, b)

TAIL_BRANCH = """    // Put nodes in vEB order in place, instead of scattering them into a second
    // array. Remapping the child pointers only reads revidx, so it runs as its own
    // pass here, leaving the reordering below as a pure permutation.
    for node in nodes.iter_mut() {
        if node.left != node.right {
            if node.left < I::MAX {
                node.left = revidx[node.left.to_usize()];
            }

            if node.right < I::MAX {
                node.right = revidx[node.right.to_usize()];
            }
        }
    }

    let root_idx = revidx[root_idx.to_usize()].to_usize();

    // Element k belongs at revidx[k]. Cycle-swapping with revidx performs exactly
    // that scatter in place. This consumes revidx, so it must run after the pointer
    // remap and after root_idx has been translated above.
    for i in 0..n {
        while revidx[i].to_usize() != i {
            let j = revidx[i].to_usize();
            nodes.swap(i, j);
            revidx.swap(i, j);
        }
    }
"""
REMAP_FN = """
// Translate a node's child pointers from sorted to vEB positions.
#[inline(always)]
fn remap_children<T, I>(node: &mut IntervalNode<T, I>, revidx: &[I])
where
    T: Clone,
    I: IntWithMax,
{
    if node.left != node.right {
        if node.left < I::MAX {
            node.left = revidx[node.left.to_usize()];
        }
        if node.right < I::MAX {
            node.right = revidx[node.right.to_usize()];
        }
    }
}

// Traverse the tree and return the size, used as a basic sanity check.
"""
if name == "fused":
    # one pass: follow the cycles of idxs (vEB position -> sorted position) with swaps, so revidx stays
    # intact and each node's child pointers are remapped as the node lands; idxs[k] = MAX marks k done
    rep(TAIL_BRANCH, """    let root_idx = revidx[root_idx.to_usize()].to_usize();

    // Put nodes in vEB order in place, in one pass. Position k takes the node at
    // sorted position idxs[k]: walk each cycle of idxs with swaps, carrying the
    // cycle's first node along, and remap child pointers through revidx (left
    // untouched) as each node lands. idxs[k] = MAX marks position k as done.
    for i in 0..n {
        if idxs[i] == I::MAX {
            continue;
        }
        let mut k = i;
        loop {
            let s = idxs[k].to_usize();
            idxs[k] = I::MAX;
            if s != i {
                nodes.swap(k, s);
            }
            remap_children(&mut nodes[k], revidx);
            if s == i {
                break;
            }
            k = s;
        }
    }
""")
    rep("\n// Traverse the tree and return the size, used as a basic sanity check.\n", REMAP_FN)
elif name == "holdone":
    # pointer remap pass as in the branch, then follow the cycles of idxs moving each node once
    # (hold the cycle's first node aside) instead of swapping (two moves per step)
    rep(TAIL_BRANCH, """    for node in nodes.iter_mut() {
        remap_children(node, revidx);
    }

    let root_idx = revidx[root_idx.to_usize()].to_usize();

    // Put nodes in vEB order in place: position k takes the node at sorted
    // position idxs[k]. Walk each cycle of idxs holding its first node aside, so
    // every node moves once. idxs[k] = MAX marks position k as done.
    let p = nodes.as_mut_ptr();
    for i in 0..n {
        let first = idxs[i];
        if first == I::MAX {
            continue;
        }
        idxs[i] = I::MAX;
        let mut s = first.to_usize();
        if s == i {
            continue;
        }
        let mut k = i;
        // SAFETY: k and s are < n (idxs is a permutation of 0..n), so every
        // pointer is in bounds. The node read out of position i is written back
        // to the last position of its cycle before the next iteration, and
        // nothing between the read and the write can panic: the cycle loop only
        // reads idxs through get_unchecked and copies nodes.
        unsafe {
            let held = std::ptr::read(p.add(i));
            while s != i {
                std::ptr::copy_nonoverlapping(p.add(s), p.add(k), 1);
                k = s;
                s = idxs.get_unchecked(k).to_usize();
                *idxs.get_unchecked_mut(k) = I::MAX;
            }
            std::ptr::write(p.add(k), held);
        }
    }
""")
    rep("\n// Traverse the tree and return the size, used as a basic sanity check.\n", REMAP_FN)
elif name == "nopreorder":
    # traverse writes the preorder (dfs) permutation straight into idxs, so TraversalInfo loses its
    # preorder field (24 -> 20 bytes per interval with u32 indexes) and the dfs-order loop goes away
    rep("    inorder: I,  // in-order visit number\n    preorder: I, // pre-order visit number\n", "    inorder: I, // in-order visit number\n")
    rep("            preorder: I::default(),\n", "")
    rep("fn traverse<T, I>(nodes: &mut [IntervalNode<T, I>]) -> Vec<TraversalInfo<I>>\n",
        "// Also writes the nodes in pre-order (dfs order) into `dfs`.\nfn traverse<T, I>(nodes: &mut [IntervalNode<T, I>], dfs: &mut [I]) -> Vec<TraversalInfo<I>>\n")
    rep("        &mut info,\n        0,\n        n,\n        0,\n        I::MAX,\n        &mut inorder,\n        &mut preorder,\n    );\n",
        "        &mut info,\n        dfs,\n        0,\n        n,\n        0,\n        I::MAX,\n        &mut inorder,\n        &mut preorder,\n    );\n")
    rep("    nodes: &mut [IntervalNode<T, I>],\n    info: &mut [TraversalInfo<I>],\n    start: usize,\n",
        "    nodes: &mut [IntervalNode<T, I>],\n    info: &mut [TraversalInfo<I>],\n    dfs: &mut [I],\n    start: usize,\n")
    rep("    info[root_idx].preorder = I::from_usize(*preorder);\n", "    dfs[*preorder] = I::from_usize(root_idx);\n")
    s = s.replace("            nodes,\n            info,\n            start,\n            root_idx,\n", "            nodes,\n            info,\n            dfs,\n            start,\n            root_idx,\n")
    s = s.replace("            nodes,\n            info,\n            root_idx + 1,\n", "            nodes,\n            info,\n            dfs,\n            root_idx + 1,\n")
    rep("""    let info = traverse(&mut nodes);
""", """    let idxs: &mut [I] = &mut vec![I::default(); n];
    let info = traverse(&mut nodes, idxs);
""")
    rep("""    let idxs: &mut [I] = &mut vec![I::default(); n];

    idxs.iter_mut()
        .enumerate()
        .for_each(|(i, idx)| *idx = I::from_usize(i));

    let tmp: &mut [I] = &mut vec![I::default(); n];

    // put in dfs order
    for i in &*idxs {
        tmp[info[i.to_usize()].preorder.to_usize()] = *i;
    }
    let (idxs, tmp) = (tmp, idxs);
""", """    // idxs already holds the nodes in dfs order (written by traverse)
    let tmp: &mut [I] = &mut vec![I::default(); n];
""")
elif name in ("hybrid", "orderlist", "hybrid-orderlist"):
    # free partition and info right after the recursion, before any reordering
    rep("""    let partition: &mut [i8] = &mut vec![0; n];
""", """    let mut partition: Vec<i8> = vec![0; n];
""")
    rep("""        idxs, tmp, partition, &info, &mut nodes, 0, n, false, 0, max_depth,
    );
""", """        idxs,
        tmp,
        &mut partition,
        &info,
        &mut nodes,
        0,
        n,
        false,
        0,
        max_depth,
    );
    // Free the recursion's scratch space before reordering, which then needs
    // at most this much on top of the nodes.
    drop(partition);
    drop(info);
""")
    gather = """    let root_idx = revidx[root_idx.to_usize()].to_usize();

    // When a node is no larger than the TraversalInfo and partition byte just
    // freed, a second node array costs no more than they did: gather into it,
    // with sequential writes and independent reads. Larger nodes are put in vEB
    // order in place below.
    if std::mem::size_of::<IntervalNode<T, I>>() <= std::mem::size_of::<TraversalInfo<I>>() + 1 {
        let veb_nodes: Vec<IntervalNode<T, I>> = idxs
            .iter()
            .map(|s| {
                let mut node = nodes[s.to_usize()].clone();
                remap_children(&mut node, revidx);
                node
            })
            .collect();
        debug_assert!(compute_tree_size(&veb_nodes, root_idx) == n);
        return (veb_nodes, root_idx, max_depth as usize);
    }

    for node in nodes.iter_mut() {
        remap_children(node, revidx);
    }
"""
    orderlist = """    // Put nodes in vEB order in place: position k takes the node at sorted
    // position idxs[k]. First list the positions of every cycle of idxs, reusing
    // revidx (no longer needed) for the list: this walks only the small idxs
    // array. Then move the nodes along the list holding each cycle's first node
    // aside: every node moves once, and since the positions come from the list,
    // the node loads do not wait on each other.
    let order = revidx;
    let mut seen = vec![0u64; n.div_ceil(64)];
    let mut len = 0;
    for i in 0..n {
        if seen[i / 64] >> (i % 64) & 1 == 1 || idxs[i].to_usize() == i {
            continue;
        }
        let mut k = i;
        loop {
            seen[k / 64] |= 1 << (k % 64);
            order[len] = I::from_usize(k);
            len += 1;
            k = idxs[k].to_usize();
            if k == i {
                break;
            }
        }
    }
    drop(seen);
    let p = nodes.as_mut_ptr();
    let mut u = 0;
    while u < len {
        let start = order[u].to_usize();
        // SAFETY: order[..len] holds positions < n, idxs is a permutation of
        // 0..n, so every pointer is in bounds; u < len inside a cycle because
        // each listed cycle ends with the position whose idxs is its start. The
        // node read out of `start` is written back at the end of its cycle, and
        // nothing in between can panic (unchecked reads and node copies only).
        unsafe {
            let held = std::ptr::read(p.add(start));
            loop {
                debug_assert!(u < len);
                let k = order.get_unchecked(u).to_usize();
                let s = idxs.get_unchecked(k).to_usize();
                u += 1;
                if s == start {
                    std::ptr::write(p.add(k), held);
                    break;
                }
                std::ptr::copy_nonoverlapping(p.add(s), p.add(k), 1);
            }
        }
    }
"""
    if name == "hybrid":
        rep(TAIL_BRANCH, """    // PHASE-NOTE: gather or in-place cycle swaps
""" .replace("    // PHASE-NOTE: gather or in-place cycle swaps\n", "") + gather + """
    // Element k belongs at revidx[k]. Cycle-swapping with revidx performs exactly
    // that scatter in place. This consumes revidx, so it must run after the pointer
    // remap and after root_idx has been translated above.
    for i in 0..n {
        while revidx[i].to_usize() != i {
            let j = revidx[i].to_usize();
            nodes.swap(i, j);
            revidx.swap(i, j);
        }
    }
""")
    elif name == "orderlist":
        rep(TAIL_BRANCH, """    let root_idx = revidx[root_idx.to_usize()].to_usize();

    for node in nodes.iter_mut() {
        remap_children(node, revidx);
    }

""" + orderlist)
    else:
        rep(TAIL_BRANCH, gather + "\n" + orderlist)
    rep("\n// Traverse the tree and return the size, used as a basic sanity check.\n", REMAP_FN)
else:
    raise SystemExit(f"unknown variant {name}")
open(p, "w").write(s)
print(f"applied variant {name} to {p}")

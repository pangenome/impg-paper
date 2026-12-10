
// Test-only accessor appended by impg-paper/experiments/coitrees/03-make-variant.sh (not part of any commit).
impl<T: Clone, I: IntWithMax> BasicCOITree<T, I> {
    #[doc(hidden)]
    pub fn raw_dump(&self) -> (usize, usize, Vec<(i32, i32, i32, usize, usize, T)>) {
        let v = self.nodes.iter().map(|n| (n.subtree_last, n.first, n.last, n.left.to_usize(), n.right.to_usize(), n.metadata.clone())).collect();
        (self.root_idx, self.height, v)
    }
}

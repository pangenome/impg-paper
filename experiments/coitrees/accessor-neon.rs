
// Test-only accessor appended by impg-paper/experiments/coitrees/03-make-variant.sh (not part of any commit).
impl<T: Clone, I: IntWithMax> NeonCOITree<T, I> {
    #[doc(hidden)]
    pub fn raw_dump(&self) -> (usize, usize, Vec<(i32, [i32; 4], [i32; 4], [T; 4], usize, usize)>) {
        let v = self.nodes.iter().map(|n| (n.subtree_last, unsafe { transmute::<i32x4, [i32; 4]>(n.firsts) }, unsafe { transmute::<i32x4, [i32; 4]>(n.lasts) }, n.metadata.clone(), n.left.to_usize(), n.right.to_usize())).collect();
        (self.root_idx, self.height, v)
    }
}

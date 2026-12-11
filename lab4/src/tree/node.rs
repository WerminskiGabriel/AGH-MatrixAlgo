use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, Serialize, Deserialize)]
pub enum HNodeKind {
    Zero,
    Leaf {
        rank: usize,
        singular_values: Vec<f64>,
        u: Vec<f64>,
        v: Vec<f64>,
    },
    Internal { children: Box<[HNode; 4]> },
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct HNode {
    pub t_min: usize,
    pub t_max: usize,
    pub s_min: usize,
    pub s_max: usize,
    pub kind: HNodeKind,
}

impl HNode {
    pub fn zero(t_min: usize, t_max: usize, s_min: usize, s_max: usize) -> Self {
        HNode { t_min, t_max, s_min, s_max, kind: HNodeKind::Zero }
    }

    #[inline]
    pub fn nrows(&self) -> usize {
        self.t_max - self.t_min
    }

    #[inline]
    pub fn ncols(&self) -> usize {
        self.s_max - self.s_min
    }

    pub fn node_counts(&self) -> (usize, usize, usize) {
        match &self.kind {
            HNodeKind::Zero => (1, 0, 0),
            HNodeKind::Leaf { .. } => (0, 1, 0),
            HNodeKind::Internal { children } => {
                let (mut z, mut r, mut i) = (0, 0, 1);
                for c in children.iter() {
                    let (cz, cr, ci) = c.node_counts();
                    z += cz;
                    r += cr;
                    i += ci;
                }
                (z, r, i)
            }
        }
    }

    pub fn depth(&self) -> usize {
        match &self.kind {
            HNodeKind::Zero | HNodeKind::Leaf { .. } => 1,
            HNodeKind::Internal { children } => {
                1 + children.iter().map(|c| c.depth()).max().unwrap_or(0)
            }
        }
    }

    pub fn stored_floats(&self) -> usize {
        match &self.kind {
            HNodeKind::Zero => 0,
            HNodeKind::Leaf { rank, .. } => *rank * (self.nrows() + self.ncols()) + *rank,
            HNodeKind::Internal { children } => children.iter().map(|c| c.stored_floats()).sum(),
        }
    }

    pub fn memory_bytes(&self) -> usize {
        self.stored_floats() * std::mem::size_of::<f64>()
    }
}

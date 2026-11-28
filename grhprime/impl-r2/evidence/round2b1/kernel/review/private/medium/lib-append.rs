pub use medium::review_hooks;

pub struct ReviewDump {
    pub n: Vec<u64>,
    pub m: Vec<u64>,
    pub scaled: bool,
    pub shift1: bool,
    pub inv4: [u64; 4],
    pub ip: Vec<u64>,
    pub r_mod_m: Vec<u64>,
    pub d1: u64,
    pub v1: u64,
}

impl Modulus {
    pub fn review_dump(&self) -> ReviewDump {
        ReviewDump {
            n: self.n.clone(),
            m: self.m.clone(),
            scaled: self.scaled,
            shift1: self.shift1,
            inv4: self.inv4,
            ip: self.ip.clone(),
            r_mod_m: self.r_mod_m.clone(),
            d1: self.d1,
            v1: self.v1,
        }
    }
}

pub fn review_neg_modinv_4(m: &[u64]) -> [u64; 4] {
    neg_modinv_4(m)
}

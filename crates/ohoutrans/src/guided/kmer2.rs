//! 有参引导专用的轻量 2-bit `u64` k-mer 编码（`A=0, C=1, G=2, T=3`）。
//!
//! 仅服务 guided 模块内的锚点索引与位点局部图（seed k ≤ 31，local k ≤ 63），
//! 与 `ohoutrans_common::kmer`（Trinity 表 `G=0,A=1,T=2,C=3`、`U256`）完全隔离，
//! 避免跨编码混淆与大整数转换开销。

#[inline]
pub fn base_bits(b: u8) -> u8 {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 0xFF,
    }
}

#[inline]
pub fn comp_base(b: u8) -> u8 {
    match b {
        b'A' | b'a' => b'T',
        b'T' | b't' => b'A',
        b'C' | b'c' => b'G',
        b'G' | b'g' => b'C',
        b'N' | b'n' => b'N',
        _ => b'N',
    }
}

#[inline]
pub fn revcomp_into(src: &[u8], dst: &mut Vec<u8>) {
    dst.reserve(src.len());
    for &b in src.iter().rev() {
        dst.push(comp_base(b));
    }
}

pub fn revcomp(src: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(src.len());
    revcomp_into(src, &mut out);
    out
}

#[inline]
pub fn mask_for(k: usize) -> u64 {
    if k == 0 {
        0
    } else {
        (1u64 << (2 * k)) - 1
    }
}

/// 滚动枚举 `seq` 中所有全长为 `k` 且只含 ACGT（大小写均可）的 canonical k-mer。
/// 回调参数 `(window_start, canon_key, fwd_is_canon)`：
/// - `window_start`：窗口首碱基在 `seq` 中的 0-based 下标；
/// - `canon_key`：`min(fwd, rc)` 的 `u64` 编码（同一 k-mer 的正反链给出相同 canon_key）；
/// - `fwd_is_canon`：窗口正链编码是否等于 canonical 编码（用于还原链方向）。
pub fn for_each_canon_u64<F: FnMut(usize, u64, bool)>(seq: &[u8], k: usize, mut f: F) {
    if k == 0 || k > 31 || seq.len() < k {
        return;
    }
    let mask = mask_for(k);
    let shift_rc = 2 * (k - 1);
    let mut fwd: u64 = 0;
    let mut rc: u64 = 0;
    let mut run: usize = 0;
    for (j, &c) in seq.iter().enumerate() {
        let b = base_bits(c);
        if b == 0xFF {
            fwd = 0;
            rc = 0;
            run = 0;
            continue;
        }
        fwd = ((fwd << 2) | u64::from(b)) & mask;
        rc = (rc >> 2) | (u64::from(b ^ 3) << shift_rc);
        run += 1;
        if run >= k {
            let pos = j + 1 - k;
            if fwd <= rc {
                f(pos, fwd, true);
            } else {
                f(pos, rc, false);
            }
        }
    }
}

/// 精确编码长度恰为 `k` 的序列的正向编码（含非 ACGT 返回 None）。
pub fn encode_fwd(seq: &[u8]) -> Option<u64> {
    if seq.is_empty() || seq.len() > 31 {
        return None;
    }
    let mut v = 0u64;
    for &c in seq {
        let b = base_bits(c);
        if b == 0xFF {
            return None;
        }
        v = (v << 2) | u64::from(b);
    }
    Some(v)
}

pub fn decode_fwd(mut val: u64, k: usize) -> Vec<u8> {
    const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];
    let mut out = vec![0u8; k];
    for i in (0..k).rev() {
        out[i] = BASES[(val & 3) as usize];
        val >>= 2;
    }
    out
}

#[cfg(test)]
pub fn canonical_of_slice(slice: &[u8]) -> Option<u64> {
    let fwd = encode_fwd(slice)?;
    let mut rc = 0u64;
    for &b in slice.iter().rev() {
        let v = base_bits(b);
        rc = (rc << 2) | u64::from(v ^ 3);
    }
    Some(fwd.min(rc))
}

/// 局部图用（支持 k 到 63）正向/反向互补编码：返回 `(fwd_val, rc_val)`，含非 ACGT 返回 None。
#[cfg(test)]
pub fn encode_pair_u64(slice: &[u8]) -> Option<(u64, u64)> {
    if slice.is_empty() || slice.len() > 63 {
        return None;
    }
    let mut fwd = 0u64;
    for &c in slice {
        let b = base_bits(c);
        if b == 0xFF {
            return None;
        }
        fwd = (fwd << 2) | u64::from(b);
    }
    let mut rc = 0u64;
    for &c in slice.iter().rev() {
        rc = (rc << 2) | u64::from(base_bits(c) ^ 3);
    }
    Some((fwd, rc))
}

/// 生成一个指定方向 val 的 rc val（k ≤ 63）。
pub fn revcomp_val_u64(val: u64, k: usize) -> u64 {
    let mut x = val;
    let mut rc = 0u64;
    for _ in 0..k {
        let b = (x & 3) ^ 3;
        rc = (rc << 2) | b;
        x >>= 2;
    }
    rc
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn revcomp_and_canon_invariance() {
        for s in [
            &b"ACGTTGCAACGT"[..],
            &b"AAAACCCCGGGGTTTT"[..],
            &b"T"[..],
            &b"GATCA"[..],
        ] {
            let rc = revcomp(s);
            assert_eq!(revcomp(&rc), s.to_ascii_uppercase());
            assert_eq!(canonical_of_slice(s), canonical_of_slice(&rc));
        }
    }

    #[test]
    fn canon_iter_skips_n_and_cross_window() {
        let seq = b"ACGTACGTNNNACGT";
        let mut hits = Vec::new();
        for_each_canon_u64(seq, 5, |pos, _key, _f| hits.push(pos));
        // 前段 ACGTACGT 长 8 → k=5 有 4 个窗口（0..=3）；后段 ACGT 长 4 < 5 → 0 个；跨 NNN 窗口不计。
        assert_eq!(hits, vec![0, 1, 2, 3]);
    }

    #[test]
    fn encode_roundtrip_and_canon_pair_match() {
        let s = b"ACGTACGTTGCA";
        let (f, r) = encode_pair_u64(s).unwrap();
        assert_eq!(decode_fwd(f, s.len()), s);
        assert_eq!(revcomp_val_u64(f, s.len()), r);
        assert_eq!(canonical_of_slice(s), Some(f.min(r)));
    }
}

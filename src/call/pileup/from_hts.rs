#![cfg(not(feature = "experimental-seqair"))]

use super::{
    indels::{IndelAllele, IndelObservation},
    overlapping_reads::{DedupInfo, NameCollector, resolve_pair},
    ref_features::{dinucleotide_run_at, homopolymer_run_at, indel_ref_window_at},
};
use crate::{call::pileup::hts_utils::*, sequence::Segment};
use crate::{
    call::{
        pileup::{Pileup, PositionInRead, SimpleRead, SimpleReads},
        process::PileupMappingParams,
    },
    utils::SequenceContext,
};
use color_eyre::eyre::{ContextCompat as _, Result, WrapErr};
use rust_htslib::bam::pileup::{Alignment, Indel, Pileup as HtsPileup};
use seqair_types::SmallVec;
use seqair_types::{Base, Strand};
use std::rc::Rc;
use tracing::trace;
use tracing::{debug, instrument};

impl Pileup {
    /// Convert a pileup from htslib into our internal Pileup representation.
    #[instrument(level = "trace", skip_all)]
    pub(crate) fn from_hts(
        pile: &HtsPileup,
        segment: Rc<Segment>,
        params: &PileupMappingParams,
        collector: &mut NameCollector,
        orientation_cache: &mut ReadOrientationCache,
        mismatch_cache: &mut ReadMismatchCache,
    ) -> Result<Pileup> {
        let pos = pile.pos();
        let idx = segment.pos_to_idx(pos)?;
        let depth = pile.depth();
        let max_reads = depth.min(params.max_coverage);
        if depth > max_reads {
            debug!(pos, depth, "Capping number of reads in pileup to {max_reads}");
        }
        let max_reads = usize::try_from(max_reads).wrap_err("max_reads exceeds usize")?;

        let mut raw_reads = Vec::with_capacity(max_reads);

        // NOTE: The pileup might have already had some reads filtered out by
        // the pileup-level filter, so we don't need to worry about flag and
        // read-group filtering here. We do still apply read masking and quality
        // filtering, however.
        let alignments = pile
            .alignments()
            .filter_map(|alignment| {
                alignment_to_read(alignment, segment.as_ref(), params, orientation_cache)
            })
            .filter(|(_, seen_base)| params.read_masking.filter(seen_base))
            .filter(|(_, seen_base)| params.quality.filter(seen_base))
            .take(max_reads);

        collector.prepare(max_reads);
        let reads = match collector {
            NameCollector::Skip => {
                for (_, read) in alignments {
                    raw_reads.push(read);
                }
                SimpleReads(raw_reads.into())
            }
            NameCollector::Collect(_) => {
                let mut to_remove = SmallVec::<usize, 16>::new();
                for (name, read) in alignments {
                    let this_idx = raw_reads.len();
                    let info = DedupInfo { idx: this_idx, base: read.base, second: read.second };
                    raw_reads.push(read);
                    if let Some(other) = collector.see(name, info) {
                        resolve_pair(&info, info.idx, &other, other.idx, &mut to_remove);
                    }
                }
                to_remove.sort_unstable();
                for &idx in to_remove.iter().rev() {
                    raw_reads.swap_remove(idx);
                }
                SimpleReads(raw_reads.into())
            }
        };

        let reference_base: Base =
            segment.sequence.get(idx).wrap_err("failed to get reference base")?.into();

        let context =
            SequenceContext::new(idx, &segment).wrap_err("failed to get sequence context")?;

        // Second pass: collect indel observations and compute depth_offset.
        // FIXME: Do in same pass
        let segment_start = segment.range.region.start as usize;
        let indel_cutoff = params.indel_end_of_read_cutoff;
        let repeat_limit = params.indel_repeat_limit;
        let mut indel_observations = SmallVec::new();
        let mut depth_offset: u32 = 0;
        let mut soft_clip_count: u32 = 0;

        for a in pile.alignments() {
            let record = a.record_view();
            let flags = record.flags();
            let (seq, qual) = record.seq_and_qual();
            let read_len = seq.len();
            let (matches, indels_in_read) = calc_cigar_data(record.raw_cigar());

            if has_soft_clip(record.raw_cigar()) {
                soft_clip_count += 1;
            }

            match a.indel() {
                Indel::None => {
                    if has_repeat_seq(&seq, 1, repeat_limit)
                        || has_repeat_seq(&seq, 2, repeat_limit)
                    {
                        depth_offset += 1;
                    }
                }
                indel => {
                    let Some(qpos) = a.qpos() else { continue };

                    // End-of-read filter (stricter than SNVs)
                    if qpos < indel_cutoff || qpos >= read_len.saturating_sub(indel_cutoff) {
                        continue;
                    }

                    let strand = orientation_cache
                        .strand_for_alignment(&a, &segment, params)
                        .unwrap_or(Strand::Unknown);

                    let mismatches =
                        mismatch_cache.mismatch_count_for_alignment(&a, &segment, strand);
                    if mismatches > params.indel_max_mismatches {
                        trace!(
                            mismatches,
                            max = params.indel_max_mismatches,
                            "Indel skipped: too many non-TAPS mismatches"
                        );
                        continue;
                    }

                    let allele = match indel {
                        Indel::Ins(len) => {
                            let start = qpos + 1;
                            let end = start + len as usize;
                            let bases: SmallVec<Base, 4> =
                                (start..end).filter_map(|i| seq.get(i).map(Base::from)).collect();
                            if bases.is_empty() {
                                continue;
                            }
                            IndelAllele::Insertion(bases)
                        }
                        Indel::Del(len) => {
                            let ref_start = (pos as usize + 1).saturating_sub(segment_start);
                            let ref_end = ref_start + len as usize;
                            let bases: SmallVec<Base, 4> = segment
                                .sequence
                                .get(ref_start..ref_end)
                                .map(|slice| slice.iter().copied().map(Base::from).collect())
                                .unwrap_or_default();
                            if bases.is_empty() {
                                continue;
                            }
                            IndelAllele::Deletion(bases)
                        }
                        Indel::None => unreachable!(),
                    };

                    let base_qual = qual.get(qpos).copied().unwrap_or(0);
                    let mapq = record.mapq();

                    let insertion_base_quals = match &allele {
                        IndelAllele::Insertion(bases) => {
                            let start = qpos + 1;
                            let end = start + bases.len();
                            (start..end).filter_map(|i| qual.get(i).copied()).collect()
                        }
                        IndelAllele::Deletion(_) => SmallVec::new(),
                    };

                    let has_repeat = has_repeat_seq(&seq, 1, repeat_limit)
                        || has_repeat_seq(&seq, 2, repeat_limit);
                    let post_del_base_qual = match &allele {
                        IndelAllele::Deletion(_) => qual.get(qpos + 1).copied().unwrap_or(0),
                        IndelAllele::Insertion(_) => 0,
                    };

                    indel_observations.push(IndelObservation {
                        allele,
                        strand,
                        reverse: flags & 0x10 != 0,
                        pos_in_read: qpos as u32,
                        read_length: read_len as u32,
                        mapq,
                        base_qual,
                        matching_bases: matches,
                        num_indels_in_read: indels_in_read,
                        insertion_base_quals,
                        post_del_base_qual,
                        has_repeat,
                    });
                }
            }
        }

        // The reference window is only needed for indel slippage features, so
        // skip the allocation at the (vast majority of) positions without indels.
        let (indel_ref_window, indel_ref_anchor) = if indel_observations.is_empty() {
            (SmallVec::new(), 0)
        } else {
            indel_ref_window_at(idx, &segment)
        };

        Ok(Pileup {
            region: segment.range.clone(),
            context,
            pos: pile.pos(),
            reads,
            reference_base,
            indel_observations,
            depth_offset,
            homopolymer_run: homopolymer_run_at(pos as usize, &segment, segment_start),
            dinucleotide_run: dinucleotide_run_at(pos as usize, &segment, segment_start),
            soft_clip_count,
            indel_ref_window,
            indel_ref_anchor,
        })
    }
}

fn alignment_to_read<'a>(
    a: Alignment<'a>,
    segment: &Segment,
    params: &PileupMappingParams,
    orientation_cache: &mut ReadOrientationCache,
) -> Option<(&'a [u8], SimpleRead)> {
    let pos = a.qpos()?;
    let record = a.record_view();
    let flags = record.flags();
    let strand = orientation_cache.strand_for_alignment(&a, segment, params)?;
    let (matches, indels) = super::hts_utils::calc_cigar_data(record.raw_cigar());
    let (seq, qual) = record.seq_and_qual();

    let before_base = pos.checked_sub(1).map(|i| Base::from(seq[i]));
    let after_base = match a.indel() {
        Indel::None if pos + 1 < seq.len() => Some(Base::from(seq[pos + 1])),
        _ => None,
    };

    Some((
        record.qname(),
        SimpleRead {
            base: seq[pos].into(),
            qual: *qual.get(pos)?,
            mapq: record.mapq(),
            strand,
            reverse: flags & 0x10 != 0,
            second: flags & 0x80 != 0,
            position: PositionInRead {
                pos: u32::try_from(pos).expect("position fits in u32"),
                read_length: u32::try_from(seq.len()).expect("read length fits in u32"),
            },
            matching_bases: matches,
            indels,
            before_base,
            after_base,
        },
    ))
}

/// Check if a CIGAR array contains a soft-clip operation (op 4).
fn has_soft_clip(cigar: &[u32]) -> bool {
    cigar.iter().any(|&c| c & 0xF == 4)
}

/// Check if first or last `cutoff` bases of a read form a repeating pattern of length `n`.
fn has_repeat_seq(seq: &rust_htslib::bam::record::Seq<'_>, n: usize, cutoff: usize) -> bool {
    let len = seq.len();
    if len < cutoff || n == 0 || cutoff < n {
        return false;
    }

    // Check start: do first `cutoff` bases repeat a pattern of length `n`?
    let start_pattern: SmallVec<u8, 4> = (0..n).filter_map(|i| seq.get(i)).collect();
    if start_pattern.len() == n {
        let start_repeat = (n..cutoff)
            .all(|i| seq.get(i).is_some_and(|b| start_pattern.get(i % n).is_some_and(|&p| b == p)));
        if start_repeat {
            return true;
        }
    }

    // Check end: do last `cutoff` bases repeat a pattern of length `n`?
    let end_start = len.saturating_sub(n);
    let end_pattern: SmallVec<u8, 4> = (end_start..len).filter_map(|i| seq.get(i)).collect();
    if end_pattern.len() == n {
        let check_start = len.saturating_sub(cutoff);
        (check_start..end_start).all(|i| {
            seq.get(i).is_some_and(|b| {
                let offset = (i - check_start) % n;
                // Align pattern index: the tail pattern repeats back from end
                end_pattern.get(offset % n).is_some_and(|&p| b == p)
            })
        })
    } else {
        false
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::call::{process::PileupMappingParams, variant_calling::VariantCallingParams};
    use crate::sequence::{ChunkRegion, Region, Segment};
    use crate::utils::default;
    use rust_htslib::bam::Record;
    use rust_htslib::bam::record::{Cigar, CigarString};

    fn test_segment(sequence: &[u8]) -> Segment {
        let start = 100u64;
        let end = start + u64::try_from(sequence.len()).expect("sequence length fits") - 1;
        Segment {
            range: ChunkRegion {
                region: Region { contig: "chrTest".into(), start, end },
                last_position: end,
                overlap_start: 0,
                overlap_end: 0,
            },
            sequence: sequence.to_vec(),
            overlap_start: 0,
            overlap_end: 0,
        }
    }

    fn test_record(qname: &[u8], flags: u16, start: i64, sequence: &[u8]) -> Record {
        let mut record = Record::new();
        let cigar = CigarString(
            vec![Cigar::Match(u32::try_from(sequence.len()).expect("sequence length fits in u32"))]
                .into(),
        );
        record.set(qname, Some(&cigar), sequence, &vec![40; sequence.len()]);
        record.set_flags(flags);
        record.set_pos(start);
        record
    }

    #[test]
    fn name_collector_skip_when_keep_overlapping() {
        let params = PileupMappingParams {
            variant_calling: VariantCallingParams { keep_overlapping_reads: true, ..default() },
            ..default()
        };
        assert!(matches!(NameCollector::new(&params), NameCollector::Skip));
    }

    #[test]
    fn name_collector_collect_by_default() {
        let params = PileupMappingParams::default();
        assert!(matches!(NameCollector::new(&params), NameCollector::Collect(_)));
    }

    #[test]
    fn mismatch_motifs_forward_tg_is_ot() {
        let segment = test_segment(b"ACGT");
        let record = test_record(b"forward-tg", 99, 100, b"ATGT");

        assert_eq!(infer_strand_from_mismatch_motifs(&record, &segment), Strand::OT);
    }

    #[test]
    fn mismatch_motifs_forward_ca_is_ob() {
        let segment = test_segment(b"CCGT");
        let record = test_record(b"forward-ca", 99, 100, b"CAGT");

        assert_eq!(infer_strand_from_mismatch_motifs(&record, &segment), Strand::OB);
    }

    #[test]
    fn mismatch_motifs_reverse_ca_is_ob() {
        let segment = test_segment(b"CCGT");
        let record = test_record(b"reverse-ca", 83, 100, b"CAGT");

        assert_eq!(infer_strand_from_mismatch_motifs(&record, &segment), Strand::OB);
    }

    #[test]
    fn mismatch_motifs_reverse_tg_is_ot() {
        let segment = test_segment(b"AAGA");
        let record = test_record(b"reverse-tg", 83, 100, b"ATGA");

        assert_eq!(infer_strand_from_mismatch_motifs(&record, &segment), Strand::OT);
    }

    #[test]
    fn mismatch_motifs_use_next_base_window_for_denovo_like_tg() {
        let segment = test_segment(b"AAGA");
        let record = test_record(b"denovo-next", 99, 100, b"ATGA");

        assert_eq!(infer_strand_from_mismatch_motifs(&record, &segment), Strand::OT);
    }

    #[test]
    fn mismatch_motifs_use_previous_base_window_for_denovo_like_ca() {
        let segment = test_segment(b"CTGT");
        let record = test_record(b"denovo-prev", 99, 100, b"CAGT");

        assert_eq!(infer_strand_from_mismatch_motifs(&record, &segment), Strand::OB);
    }

    #[test]
    fn mismatch_motif_tie_break_is_reproducible() {
        let segment = test_segment(b"AAAA");
        let record = test_record(b"no-evidence", 99, 100, b"CCCC");

        let first = infer_strand_from_mismatch_motifs(&record, &segment);
        let second = infer_strand_from_mismatch_motifs(&record, &segment);

        assert_eq!(first, second);
        assert!(matches!(first, Strand::OT | Strand::OB));
    }
}

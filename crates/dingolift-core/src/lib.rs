// DingoLift: GPL-3.0 Rust-accelerated Liftoff 1.6.3 flavor.
// PyO3 0.30 (abi3-py311) Python bindings for dingolift._rust_core.

pub mod gff_store;
pub mod lift_core;

#[cfg(feature = "extension-module")]
mod py_bindings {
    use std::path::PathBuf;

    use pyo3::exceptions::{PyKeyError, PyRuntimeError, PyValueError};
    use pyo3::prelude::*;
    use pyo3::types::{PyDict, PyList};
    use rustc_hash::FxHashMap;

    use crate::gff_store::{FeatureRecord, GffStore};
    use crate::lift_core::{
        check_cds_batch, extract_gene_sequences, find_best_mapping, parse_alignment_files,
        polish_align_exon, reverse_complement, translate_dna, AlignedBlock, CdsCheckInput,
        FastaReader,
    };

    fn feature_to_py_tuple<'py>(py: Python<'py>, rec: &FeatureRecord) -> PyResult<Py<PyAny>> {
        let attrs = PyDict::new(py);
        for (k, v) in &rec.attributes {
            attrs.set_item(k, v)?;
        }
        let tup = (
            rec.id.as_str(),
            rec.featuretype.as_str(),
            rec.seqid.as_str(),
            rec.source.as_str(),
            rec.strand.as_str(),
            rec.start,
            rec.end,
            attrs,
        );
        Ok(tup.into_pyobject(py)?.into_any().unbind())
    }

    #[pyclass]
    pub struct RustGffStore {
        inner: GffStore,
    }

    #[pymethods]
    impl RustGffStore {
        #[new]
        #[pyo3(signature = (path, disable_infer_transcripts=true, disable_infer_genes=true))]
        fn new(
            path: &str,
            disable_infer_transcripts: bool,
            disable_infer_genes: bool,
        ) -> PyResult<Self> {
            let store = GffStore::from_file(
                std::path::Path::new(path),
                disable_infer_transcripts,
                disable_infer_genes,
            )
            .map_err(PyValueError::new_err)?;
            Ok(Self { inner: store })
        }

        #[staticmethod]
        #[pyo3(signature = (text, disable_infer_transcripts=true, disable_infer_genes=true))]
        fn from_string(
            text: &str,
            disable_infer_transcripts: bool,
            disable_infer_genes: bool,
        ) -> PyResult<Self> {
            let store = GffStore::from_str(text, disable_infer_transcripts, disable_infer_genes)
                .map_err(PyValueError::new_err)?;
            Ok(Self { inner: store })
        }

        #[getter]
        fn fmt(&self) -> &str {
            &self.inner.fmt
        }

        fn __len__(&self) -> usize {
            self.inner.features.len()
        }

        fn featuretypes(&self) -> Vec<String> {
            self.inner.featuretypes.clone()
        }

        fn get_feature(&self, py: Python<'_>, feature_id: &str) -> PyResult<Py<PyAny>> {
            let Some(&idx) = self.inner.id_to_idx.get(feature_id) else {
                return Err(PyKeyError::new_err(format!("Feature '{}' not found", feature_id)));
            };
            feature_to_py_tuple(py, &self.inner.features[idx])
        }

        #[pyo3(signature = (feature_id, level=None))]
        fn parents(
            &self,
            py: Python<'_>,
            feature_id: &str,
            level: Option<usize>,
        ) -> PyResult<Py<PyList>> {
            let out = PyList::empty(py);
            if let Some(&idx) = self.inner.id_to_idx.get(feature_id) {
                for p_idx in self.inner.ancestors(idx, level) {
                    out.append(feature_to_py_tuple(py, &self.inner.features[p_idx])?)?;
                }
            }
            Ok(out.unbind())
        }

        #[pyo3(signature = (feature_id, level=None))]
        fn children(
            &self,
            py: Python<'_>,
            feature_id: &str,
            level: Option<usize>,
        ) -> PyResult<Py<PyList>> {
            let out = PyList::empty(py);
            if let Some(&idx) = self.inner.id_to_idx.get(feature_id) {
                for c_idx in self.inner.descendants(idx, level) {
                    out.append(feature_to_py_tuple(py, &self.inner.features[c_idx])?)?;
                }
            }
            Ok(out.unbind())
        }

        fn features_of_type(&self, py: Python<'_>, featuretype: &str) -> PyResult<Py<PyList>> {
            let out = PyList::empty(py);
            for rec in &self.inner.features {
                if rec.featuretype == featuretype {
                    out.append(feature_to_py_tuple(py, rec)?)?;
                }
            }
            Ok(out.unbind())
        }

        fn build_hierarchy(
            &self,
            py: Python<'_>,
            parent_types: Vec<String>,
        ) -> PyResult<(Py<PyList>, Py<PyList>, Py<PyDict>, Vec<String>)> {
            let h = self.inner.build_hierarchy(&parent_types);
            let py_parents = PyList::empty(py);
            for p in &h.parents {
                py_parents.append(feature_to_py_tuple(py, p)?)?;
            }
            let py_inter = PyList::empty(py);
            for m in &h.intermediates {
                py_inter.append(feature_to_py_tuple(py, m)?)?;
            }
            let py_children = PyDict::new(py);
            for (pid, kids) in &h.children {
                let klist = PyList::empty(py);
                for k in kids {
                    klist.append(feature_to_py_tuple(py, k)?)?;
                }
                py_children.set_item(pid, klist)?;
            }
            Ok((
                py_parents.unbind(),
                py_inter.unbind(),
                py_children.unbind(),
                h.parent_order,
            ))
        }
    }

    #[pyfunction]
    fn backend_info(py: Python<'_>) -> PyResult<Py<PyDict>> {
        let d = PyDict::new(py);
        d.set_item("active", "rust")?;
        d.set_item("abi", "abi3-py311")?;
        d.set_item("crate_version", env!("CARGO_PKG_VERSION"))?;
        d.set_item("libhts_linked", false)?;
        Ok(d.unbind())
    }

    #[pyfunction]
    fn fasta_chrom_lengths(path: &str) -> PyResult<Vec<(String, usize)>> {
        let reader = FastaReader::open(std::path::Path::new(path))
            .map_err(PyRuntimeError::new_err)?;
        let mut out = Vec::new();
        for name in reader.chrom_names() {
            if let Some(len) = reader.chrom_len(name) {
                out.push((name.clone(), len));
            }
        }
        Ok(out)
    }

    #[pyfunction]
    fn fasta_fetch(path: &str, chrom: &str, start0: usize, end0: usize) -> PyResult<String> {
        let reader = FastaReader::open(std::path::Path::new(path))
            .map_err(PyRuntimeError::new_err)?;
        let bytes = reader
            .fetch(chrom, start0, end0)
            .map_err(PyRuntimeError::new_err)?;
        String::from_utf8(bytes).map_err(|e| PyRuntimeError::new_err(e.to_string()))
    }

    #[pyfunction]
    fn write_target_chrom_fasta(
        target_fasta: &str,
        chrom: &str,
        out_path: &str,
    ) -> PyResult<usize> {
        let reader = FastaReader::open(std::path::Path::new(target_fasta))
            .map_err(PyRuntimeError::new_err)?;
        let len = reader
            .chrom_len(chrom)
            .ok_or_else(|| PyKeyError::new_err(format!("Target contig '{}' not found", chrom)))?;
        let seq = reader
            .fetch(chrom, 0, len)
            .map_err(PyRuntimeError::new_err)?;
        let mut out = std::io::BufWriter::with_capacity(
            256 * 1024,
            std::fs::File::create(out_path).map_err(|e| PyRuntimeError::new_err(e.to_string()))?,
        );
        use std::io::Write;
        out.write_all(b">")
            .and_then(|_| out.write_all(chrom.as_bytes()))
            .and_then(|_| out.write_all(b"\n"))
            .and_then(|_| out.write_all(&seq))
            .and_then(|_| out.flush())
            .map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
        Ok(len)
    }

    #[pyfunction]
    #[pyo3(signature = (fasta_path, parents, out_path, chrom_filter=None, flank=0.0, append=false))]
    fn extract_gene_sequences_rs(
        fasta_path: &str,
        parents: Vec<(String, String, i64, i64)>,
        out_path: &str,
        chrom_filter: Option<&str>,
        flank: f64,
        append: bool,
    ) -> PyResult<Vec<(String, i64, i64)>> {
        extract_gene_sequences(
            std::path::Path::new(fasta_path),
            &parents,
            chrom_filter,
            flank,
            std::path::Path::new(out_path),
            append,
        )
        .map_err(PyRuntimeError::new_err)
    }

    type PyBlockTuple = (i64, String, String, i64, i64, i64, i64, bool, Vec<i64>);

    #[pyfunction]
    fn parse_alignment_files_rs(
        paths: Vec<String>,
        parent_bounds_list: Vec<(String, i64, i64)>,
        merged_children_list: Vec<(String, Vec<(i64, i64)>)>,
        search_type: &str,
    ) -> PyResult<(Vec<(String, Vec<PyBlockTuple>)>, Vec<String>)> {
        let mut parent_bounds: FxHashMap<String, (i64, i64)> = FxHashMap::default();
        for (id, s, e) in parent_bounds_list {
            parent_bounds.insert(id, (s, e));
        }
        let mut merged_children: FxHashMap<String, Vec<(i64, i64)>> = FxHashMap::default();
        for (id, ivs) in merged_children_list {
            merged_children.insert(id, ivs);
        }
        let path_bufs: Vec<PathBuf> = paths.into_iter().map(PathBuf::from).collect();
        let path_refs: Vec<&std::path::Path> = path_bufs.iter().map(|p| p.as_path()).collect();
        let (blocks_map, unmapped) =
            parse_alignment_files(&path_refs, &parent_bounds, &merged_children, search_type)
                .map_err(PyRuntimeError::new_err)?;

        let mut out = Vec::with_capacity(blocks_map.len());
        for (qname, blocks) in blocks_map {
            let tuples: Vec<PyBlockTuple> = blocks
                .into_iter()
                .map(|b| {
                    (
                        b.aln_id,
                        b.query_name,
                        b.reference_name,
                        b.query_block_start,
                        b.query_block_end,
                        b.reference_block_start,
                        b.reference_block_end,
                        b.is_reverse,
                        b.mismatches,
                    )
                })
                .collect();
            out.push((qname, tuples));
        }
        Ok((out, unmapped))
    }

    #[pyfunction]
    #[pyo3(signature = (blocks, parent_start, parent_end, parent_strand, children, previous_feature_start, previous_feature_ref_start, previous_gene_seq, mismatch_penalty, gap_open, gap_extend, distance_factor, forbidden_intervals))]
    #[allow(clippy::too_many_arguments)]
    fn find_best_mapping_rs(
        blocks: Vec<PyBlockTuple>,
        parent_start: i64,
        parent_end: i64,
        parent_strand: &str,
        children: Vec<(i64, i64)>,
        previous_feature_start: i64,
        previous_feature_ref_start: i64,
        previous_gene_seq: &str,
        mismatch_penalty: i64,
        gap_open: i64,
        gap_extend: i64,
        distance_factor: f64,
        forbidden_intervals: Vec<(String, String, i64, i64)>,
    ) -> PyResult<(Vec<(usize, String, String, i64, i64)>, f64, f64)> {
        let rust_blocks: Vec<AlignedBlock> = blocks
            .into_iter()
            .map(
                |(aln_id, qn, rn, qbs, qbe, rbs, rbe, is_rev, mismatches)| AlignedBlock {
                    aln_id,
                    query_name: qn,
                    reference_name: rn,
                    query_block_start: qbs,
                    query_block_end: qbe,
                    reference_block_start: rbs,
                    reference_block_end: rbe,
                    is_reverse: is_rev,
                    mismatches,
                },
            )
            .collect();
        let res = find_best_mapping(
            rust_blocks,
            parent_start,
            parent_end,
            parent_strand,
            &children,
            previous_feature_start,
            previous_feature_ref_start,
            previous_gene_seq,
            mismatch_penalty,
            gap_open,
            gap_extend,
            distance_factor,
            &forbidden_intervals,
        );
        let mapped = res
            .mapped_children
            .into_iter()
            .map(|c| (c.child_idx, c.seqid, c.strand, c.start, c.end))
            .collect();
        Ok((mapped, res.coverage, res.seq_id))
    }

    type PyCdsInput = (
        String,
        String,
        String,
        Vec<(String, i64, i64)>,
        String,
        Vec<(String, i64, i64)>,
    );
    type PyCdsOutput = (String, String, bool, bool, Option<String>);

    #[pyfunction]
    fn check_cds_batch_rs(
        ref_fasta_path: &str,
        target_fasta_path: &str,
        inputs: Vec<PyCdsInput>,
    ) -> PyResult<Vec<PyCdsOutput>> {
        let rust_inputs: Vec<CdsCheckInput> = inputs
            .into_iter()
            .map(
                |(gene_key, tx_id, target_strand, target_intervals, ref_strand, ref_intervals)| {
                    CdsCheckInput {
                        gene_key,
                        tx_id,
                        target_strand,
                        target_intervals,
                        ref_strand,
                        ref_intervals,
                    }
                },
            )
            .collect();
        let out = check_cds_batch(
            std::path::Path::new(ref_fasta_path),
            std::path::Path::new(target_fasta_path),
            &rust_inputs,
        )
        .map_err(PyRuntimeError::new_err)?;
        Ok(out
            .into_iter()
            .map(|r| {
                (
                    r.gene_key,
                    r.tx_id,
                    r.matches_ref_protein,
                    r.valid_orf,
                    r.status_attr.map(|s| s.to_string()),
                )
            })
            .collect())
    }

    #[pyfunction]
    #[pyo3(signature = (ref_exon_seq, target_seq, hard_clip_start=0, coding_match=3, noncoding_match=2, mismatch=-4, gap_open=10, gap_extend=1))]
    #[allow(clippy::too_many_arguments)]
    fn polish_align_exon_rs(
        ref_exon_seq: &str,
        target_seq: &str,
        hard_clip_start: i64,
        coding_match: i32,
        noncoding_match: i32,
        mismatch: i32,
        gap_open: i32,
        gap_extend: i32,
    ) -> PyResult<(String, usize)> {
        Ok(polish_align_exon(
            ref_exon_seq,
            target_seq,
            hard_clip_start,
            coding_match,
            noncoding_match,
            mismatch,
            gap_open,
            gap_extend,
        ))
    }

    #[pyfunction]
    fn reverse_complement_rs(seq: &str) -> String {
        String::from_utf8(reverse_complement(seq.as_bytes())).unwrap_or_default()
    }

    #[pyfunction]
    fn translate_dna_rs(seq: &str) -> String {
        String::from_utf8(translate_dna(seq.as_bytes())).unwrap_or_default()
    }

    #[pymodule]
    fn _rust_core(m: &Bound<'_, PyModule>) -> PyResult<()> {
        m.add_class::<RustGffStore>()?;
        m.add_function(wrap_pyfunction!(backend_info, m)?)?;
        m.add_function(wrap_pyfunction!(fasta_chrom_lengths, m)?)?;
        m.add_function(wrap_pyfunction!(fasta_fetch, m)?)?;
        m.add_function(wrap_pyfunction!(write_target_chrom_fasta, m)?)?;
        m.add_function(wrap_pyfunction!(extract_gene_sequences_rs, m)?)?;
        m.add_function(wrap_pyfunction!(parse_alignment_files_rs, m)?)?;
        m.add_function(wrap_pyfunction!(find_best_mapping_rs, m)?)?;
        m.add_function(wrap_pyfunction!(check_cds_batch_rs, m)?)?;
        m.add_function(wrap_pyfunction!(polish_align_exon_rs, m)?)?;
        m.add_function(wrap_pyfunction!(reverse_complement_rs, m)?)?;
        m.add_function(wrap_pyfunction!(translate_dna_rs, m)?)?;
        Ok(())
    }
}

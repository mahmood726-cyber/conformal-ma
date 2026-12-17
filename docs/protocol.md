> **Correction notice (17 December 2026).** The coverage claims in this early protocol are not supported. Conformal intervals did not cover better than standard intervals when evaluated out of sample; the apparent advantage came from grading each interval on data used to build it. See `README.md`. The text below is kept as history.

        # Conformal Ma: Protocol Registration

        **Author:** Mahmood Ahmad, Royal Free Hospital, London, UK
        **ORCID:** 0009-0003-7781-4478
        **Registration Date:** 2026-03-28
        **Repository:** https://github.com/mahmood726-cyber/conformal-ma.git

        ## Objective

        ConformalMA applies conformal prediction to meta-analysis, producing distribution-free prediction intervals with valid finite-sample coverage guarantees across heterogeneous study populations.

        ## Methods

        This project employs a deterministic, TruthCert-certified pipeline for evidence synthesis. All analytical choices are pre-specified in this protocol document prior to data analysis. The implementation uses versioned code with fixed random seeds where applicable, structured input schemas, and automated validation against reference outputs. Provenance is recorded via hash-linked evidence locators in accordance with the TruthCert framework. Statistical methods follow established meta-analytic guidelines (Cochrane Handbook, PRISMA 2020) and are validated against reference implementations in R (metafor, meta) or Python with tolerance ≤ 1×10⁻⁶.

        ## Availability

        - Code: https://github.com/mahmood726-cyber/conformal-ma.git
        - Dashboard: https://mahmood726-cyber.github.io/conformal-ma/

        ---

        **AI Disclosure Statement**

This work represents a compiler-generated evidence micro-publication (i.e., a structured, pipeline-based synthesis output). AI is used as a constrained synthesis engine operating on structured inputs and predefined rules, rather than as an autonomous author. Deterministic components of the pipeline, together with versioned, reproducible evidence capsules (TruthCert), are designed to support transparent and auditable outputs. All results and text were reviewed and verified by the author, who takes full responsibility for the content. The workflow operationalises key transparency and reporting principles consistent with CONSORT-AI/SPIRIT-AI, including explicit input specification, predefined schemas, logged human-AI interaction, and reproducible outputs.

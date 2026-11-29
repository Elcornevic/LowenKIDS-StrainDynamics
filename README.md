# LowenKIDS-StrainDynamics
Bioinformatic and phylogenetic pipeline (R, Python, ETE 3) analyzing strain-level genetic distances, longitudinal persistence/turnover, and household transmission across 932 gut microbiome SGBs in the LöwenKIDS cohort using StrainPhlAn4 outputs.

```mermaid
%%{init: {'theme': 'base', 'themeVariables': { 'primaryColor': '#003366', 'primaryTextColor': '#ffffff', 'primaryBorderColor': '#003366', 'lineColor': '#475569', 'secondaryColor': '#00809D', 'tertiaryColor': '#F1F5F9', 'fontFamily': 'Arial'}}}%%
flowchart LR
    %% ===== STAGE 1 =====
    subgraph S1["1 · Ingestion & QC (Bash / R)"]
        direction TB
        A1["<b>Raw StrainPhlAn4 Assets (932 SGBs):</b><br/><br/>RAxML_bestTree.tre *.concatenated.aln *.mutation<br/>*.polymorphic    *.info  _mutation_rates"]
        A2["<b>Reconciliation & Metadata Join</b><br/>Audit sample counts,<br/>Map CHOCOPhlAn taxonomy,<br/>Link household_id, timestamp & role ('Kid'),<br/>Flag outliers"]
        A3["<b>Coverage & Power Stratification</b><br/>All 932 SGBs vs. subsets:<br/>n_households & n_kids_multi_hh (&gt;1 sample in .aln)"]
        A1 --> A2 --> A3
    end
    %% ===== STAGE 2 =====
    subgraph S2["2 · Distances & ETE 3 (Python)"]
        direction TB
        B1["<b>Pairwise Mutation & Polymorphism</b><br/><br/>Melt *.mutation  -&gt; n(n-1)/2 pairs d_mut(i, j)<br/>Flag high-diversity / mixed samples (*.polymorphic)"]
        B2["<b>ETE 3 Patristic & Topology Engine</b><br/><br/>Midpoint-root RAxML_bestTree.tre<br/><br/>Patristic d_pat(i, j)<br/>Spearman ρ(d_mut, d_pat)<br/><br/>NN_HH &amp; clade clustering"]
        B1 --> B2
    end

    %% ===== STAGE 3 =====
    subgraph S3["3 · Pairs & Cutoff τ (R / Python)"]
        direction TB
        C1["<b>Relational Pair Classification</b><br/><br/>Within-HH (W_s) vs. Between-HH (B_s)<br/><br/>Δt &amp; host roles<br/><br/>Exclude technical replicates (Δt = 0, same subject)"]
        C2["<b>Strain Cutoff τ &amp; Drift Context</b><br/><br/>Calibrate/benchmark τ_mut &amp; τ_pat + sensitivity grid (τ)<br/><br/>Neutral drift<br/>E[d(Δt)] = μ_s·Δt + d_0 &amp; Δd_excess"]
        C1 --> C2
    end

    %% ===== STAGE 4 =====
    subgraph S4["4 · Main Qs (R / Python)"]
        direction TB
        D1["<b>Q1 · Longitudinal Within-Host Dynamics</b><br/>Persistence (d &le; τ) vs. Replacement (d &gt; τ) &amp; Resurgence<br/>Mixed model d ~ Δt · Survival t_1/2 &amp; P_poly checks"]
        D2["<b>Q2 · Within- vs. Between-HH Structure</b><br/>Mann-Whitney U + 9,999 permutations (BH-FDR)<br/>Δ_med, R_med, Cliff's δ · Sharing rate P_intra vs. P_inter · ETE 3 clades"]
    end

    %% ===== STAGE 5 =====
    subgraph S5["5 · Cross-SGB Synthesis (932 SGBs)"]
        direction TB
        E1["<b>Master 932-SGB Synthesis Matrix</b><br/><br/>Unify coverage, Q1, Q2, ETE 3, P_poly &amp; μ_s"]
        E2["<b>Ecological &amp; Taxonomic Drivers</b><br/><br/>4-quadrant typology (PR_s vs. OR_HH)<br/>Phylum/Family/Genus contrasts &amp; trait predictors"]
        E1 --> E2
    end

    %% ===== STAGE 6 =====
    subgraph S6["6 · Validation & Outputs"]
        direction TB
        F1["<b>Sensitivity &amp; Concordance QC</b><br/><br/>τ cutoff grid, <br/> Tiers A/B/C,  .mutation vs. ETE 3"]
        F2["<b>Thesis &amp; Reproducibility Outputs</b><br/><br/>GitHub repo, Main figures, Manuscript &amp; defense<br/>(Apr 2027)"]
        F1 --> F2
    end

    %% ===== CONNECTIONS =====
    S1 --> S2 --> S3
    C2 --> D1
    C2 --> D2
    D1 --> S5
    D2 --> S5
    S5 --> S6

    %% ===== HZI STYLING =====
    style S1 fill:#F0F7FF,stroke:#003366,stroke-width:2px,color:#003366
    style S2 fill:#F0FDFA,stroke:#00809D,stroke-width:2px,color:#00607A
    style S3 fill:#EEF2FF,stroke:#3730A3,stroke-width:2px,color:#312E81
    style S4 fill:#FFF5F5,stroke:#C81E32,stroke-width:2px,color:#9B1C1C
    style S5 fill:#FFFBEB,stroke:#B45309,stroke-width:2px,color:#78350F
    style S6 fill:#F8FAFC,stroke:#0F172A,stroke-width:2px,color:#0F172A

    style A1 fill:#003366,stroke:#003366,color:#ffffff
    style A2 fill:#ffffff,stroke:#003366,color:#0F172A
    style A3 fill:#ffffff,stroke:#003366,color:#0F172A

    style B1 fill:#00809D,stroke:#00809D,color:#ffffff
    style B2 fill:#ffffff,stroke:#00809D,color:#0F172A

    style C1 fill:#3730A3,stroke:#3730A3,color:#ffffff
    style C2 fill:#ffffff,stroke:#3730A3,color:#0F172A

    style D1 fill:#C81E32,stroke:#C81E32,color:#ffffff
    style D2 fill:#D97706,stroke:#D97706,color:#ffffff

    style E1 fill:#B45309,stroke:#B45309,color:#ffffff
    style E2 fill:#ffffff,stroke:#B45309,color:#0F172A

    style F1 fill:#0F172A,stroke:#0F172A,color:#ffffff
    style F2 fill:#ffffff,stroke:#0F172A,color:#0F172A
```

# ============================================
# Genomic Variant Database
# Author: Padma Shree
# Phase 2 - Project 4
# Features: SQLite DB, Add/Search/Delete,
#            VCF import, Filter, Visualize, CSV
# ============================================

import sqlite3
import csv
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from datetime import datetime

# ─────────────────────────────────────────────
# DATABASE SETUP
# ─────────────────────────────────────────────

DB_FILE = "genomic_variants.db"

def create_database():
    """Create the SQLite database and variants table."""
    conn = sqlite3.connect(DB_FILE)
    c    = conn.cursor()
    c.execute("""
        CREATE TABLE IF NOT EXISTS variants (
            id                   INTEGER PRIMARY KEY AUTOINCREMENT,
            chrom                TEXT NOT NULL,
            position             INTEGER NOT NULL,
            rsid                 TEXT,
            ref_allele           TEXT NOT NULL,
            alt_allele           TEXT NOT NULL,
            gene                 TEXT,
            disease              TEXT,
            clinical_significance TEXT DEFAULT 'Unknown',
            frequency            REAL DEFAULT 0.0,
            notes                TEXT,
            date_added           TEXT
        )
    """)
    conn.commit()
    conn.close()
    print("   Database created/connected successfully!")

def get_connection():
    """Get database connection."""
    return sqlite3.connect(DB_FILE)

# ─────────────────────────────────────────────
# ADD VARIANT
# ─────────────────────────────────────────────

def add_variant(chrom, position, rsid, ref, alt,
                gene, disease, significance, frequency, notes):
    """Add a single variant to the database."""
    conn = get_connection()
    c    = conn.cursor()
    c.execute("""
        INSERT INTO variants
        (chrom, position, rsid, ref_allele, alt_allele,
         gene, disease, clinical_significance, frequency, notes, date_added)
        VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
    """, (chrom, position, rsid, ref, alt,
          gene, disease, significance, frequency, notes,
          datetime.now().strftime("%Y-%m-%d %H:%M:%S")))
    conn.commit()
    variant_id = c.lastrowid
    conn.close()
    return variant_id

# ─────────────────────────────────────────────
# SEARCH VARIANTS
# ─────────────────────────────────────────────

def search_variants(query=None, field="gene"):
    """Search variants by gene, disease, chrom or rsid."""
    conn = get_connection()
    c    = conn.cursor()
    if query:
        c.execute(f"""
            SELECT * FROM variants
            WHERE {field} LIKE ?
            ORDER BY chrom, position
        """, (f"%{query}%",))
    else:
        c.execute("SELECT * FROM variants ORDER BY chrom, position")
    results = c.fetchall()
    conn.close()
    return results

def filter_variants(significance=None, chrom=None, min_freq=None, max_freq=None):
    """Filter variants by clinical significance, chromosome or frequency."""
    conn  = get_connection()
    c     = conn.cursor()
    query = "SELECT * FROM variants WHERE 1=1"
    params = []
    if significance:
        query += " AND clinical_significance = ?"
        params.append(significance)
    if chrom:
        query += " AND chrom = ?"
        params.append(chrom)
    if min_freq is not None:
        query += " AND frequency >= ?"
        params.append(min_freq)
    if max_freq is not None:
        query += " AND frequency <= ?"
        params.append(max_freq)
    query += " ORDER BY chrom, position"
    c.execute(query, params)
    results = c.fetchall()
    conn.close()
    return results

# ─────────────────────────────────────────────
# DELETE VARIANT
# ─────────────────────────────────────────────

def delete_variant(variant_id):
    """Delete a variant by ID."""
    conn = get_connection()
    c    = conn.cursor()
    c.execute("DELETE FROM variants WHERE id = ?", (variant_id,))
    conn.commit()
    affected = c.rowcount
    conn.close()
    return affected > 0

# ─────────────────────────────────────────────
# GET STATISTICS
# ─────────────────────────────────────────────

def get_statistics():
    """Get database statistics."""
    conn = get_connection()
    c    = conn.cursor()
    c.execute("SELECT COUNT(*) FROM variants")
    total = c.fetchone()[0]
    c.execute("SELECT clinical_significance, COUNT(*) FROM variants GROUP BY clinical_significance")
    sig_counts = dict(c.fetchall())
    c.execute("SELECT chrom, COUNT(*) FROM variants GROUP BY chrom ORDER BY COUNT(*) DESC")
    chrom_counts = dict(c.fetchall())
    c.execute("SELECT gene, COUNT(*) FROM variants WHERE gene IS NOT NULL GROUP BY gene ORDER BY COUNT(*) DESC LIMIT 10")
    gene_counts = dict(c.fetchall())
    c.execute("SELECT disease, COUNT(*) FROM variants WHERE disease IS NOT NULL GROUP BY disease ORDER BY COUNT(*) DESC LIMIT 10")
    disease_counts = dict(c.fetchall())
    conn.close()
    return {
        "total"          : total,
        "by_significance": sig_counts,
        "by_chrom"       : chrom_counts,
        "by_gene"        : gene_counts,
        "by_disease"     : disease_counts
    }

# ─────────────────────────────────────────────
# IMPORT VCF FILE
# ─────────────────────────────────────────────

def import_vcf(filepath):
    """Import variants from a VCF file."""
    if not os.path.exists(filepath):
        print(f"   File not found: {filepath}")
        return 0
    count = 0
    conn  = get_connection()
    c     = conn.cursor()
    with open(filepath, "r") as f:
        for line in f:
            line = line.strip()
            if line.startswith("#") or not line:
                continue
            parts = line.split("\t")
            if len(parts) < 5:
                continue
            chrom = parts[0]
            pos   = int(parts[1]) if parts[1].isdigit() else 0
            rsid  = parts[2] if parts[2] != "." else None
            ref   = parts[3]
            alt   = parts[4]
            qual  = parts[5] if len(parts) > 5 else "."
            c.execute("""
                INSERT INTO variants
                (chrom, position, rsid, ref_allele, alt_allele,
                 clinical_significance, date_added)
                VALUES (?, ?, ?, ?, ?, ?, ?)
            """, (chrom, pos, rsid, ref, alt, "Unknown",
                  datetime.now().strftime("%Y-%m-%d %H:%M:%S")))
            count += 1
    conn.commit()
    conn.close()
    return count

# ─────────────────────────────────────────────
# CREATE SAMPLE VCF
# ─────────────────────────────────────────────

def create_sample_vcf():
    """Create a sample VCF file for testing."""
    vcf_content = """##fileformat=VCFv4.2
##source=SampleData
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t925952\trs1234567\tG\tA\t99\tPASS\t.
chr1\t931279\trs2345678\tC\tT\t95\tPASS\t.
chr2\t1234567\trs3456789\tA\tG\t88\tPASS\t.
chr2\t2345678\trs4567890\tT\tC\t92\tPASS\t.
chr3\t3456789\trs5678901\tG\tT\t75\tPASS\t.
chr7\t4567890\trs6789012\tC\tA\t85\tPASS\t.
chr11\t5678901\trs7890123\tA\tT\t90\tPASS\t.
chr17\t41234470\trs80357906\tA\tG\t99\tPASS\t.
chr17\t41245237\trs28897696\tG\tA\t97\tPASS\t.
chrX\t1234567\trs9012345\tC\tT\t80\tPASS\t.
"""
    with open("sample.vcf", "w") as f:
        f.write(vcf_content)
    print("   Sample VCF file created: sample.vcf")
    return "sample.vcf"

# ─────────────────────────────────────────────
# EXPORT TO CSV
# ─────────────────────────────────────────────

def export_to_csv(variants, filename=None):
    """Export variants to CSV file."""
    if not filename:
        timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
        filename  = f"variants_export_{timestamp}.csv"
    with open(filename, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["ID", "Chrom", "Position", "RSID",
                         "Ref", "Alt", "Gene", "Disease",
                         "Significance", "Frequency", "Notes", "Date Added"])
        writer.writerows(variants)
    print(f"   Exported {len(variants)} variants to: {filename}")
    return filename

# ─────────────────────────────────────────────
# VISUALIZE
# ─────────────────────────────────────────────

def visualize_variants():
    """Generate variant database statistics charts."""
    stats = get_statistics()
    if stats["total"] == 0:
        print("   No variants to visualize!")
        return

    fig = plt.figure(figsize=(16, 12))
    fig.suptitle("Genomic Variant Database — Statistics Dashboard",
                fontsize=14, fontweight="bold")
    gs  = gridspec.GridSpec(2, 2, figure=fig)

    # Chart 1 — Clinical significance
    ax1 = fig.add_subplot(gs[0, 0])
    if stats["by_significance"]:
        sig_colors = {
            "Pathogenic"            : "#E91E63",
            "Likely pathogenic"     : "#FF9800",
            "Benign"               : "#4CAF50",
            "Likely benign"        : "#8BC34A",
            "Uncertain significance": "#9E9E9E",
            "Unknown"              : "#607D8B"
        }
        labels = list(stats["by_significance"].keys())
        values = list(stats["by_significance"].values())
        colors = [sig_colors.get(l, "#9E9E9E") for l in labels]
        ax1.pie(values, labels=labels, colors=colors,
               autopct="%1.1f%%", startangle=90)
    ax1.set_title("Clinical Significance", fontweight="bold")

    # Chart 2 — Variants by chromosome
    ax2 = fig.add_subplot(gs[0, 1])
    if stats["by_chrom"]:
        chroms = list(stats["by_chrom"].keys())[:10]
        counts = [stats["by_chrom"][c] for c in chroms]
        bars   = ax2.bar(chroms, counts, color="#2196F3", edgecolor="black")
        for bar, val in zip(bars, counts):
            ax2.text(bar.get_x() + bar.get_width()/2,
                    bar.get_height() + 0.1, str(val),
                    ha="center", fontsize=9, fontweight="bold")
        ax2.set_title("Variants by Chromosome", fontweight="bold")
        ax2.set_xlabel("Chromosome")
        ax2.set_ylabel("Count")
        plt.setp(ax2.xaxis.get_majorticklabels(), rotation=45)

    # Chart 3 — Top genes
    ax3 = fig.add_subplot(gs[1, 0])
    if stats["by_gene"]:
        genes  = list(stats["by_gene"].keys())[:8]
        gcounts = [stats["by_gene"][g] for g in genes]
        bars3  = ax3.barh(genes, gcounts, color="#9C27B0", edgecolor="black")
        for bar, val in zip(bars3, gcounts):
            ax3.text(val + 0.05, bar.get_y() + bar.get_height()/2,
                    str(val), va="center", fontsize=9, fontweight="bold")
        ax3.set_title("Top Genes", fontweight="bold")
        ax3.set_xlabel("Variant Count")

    # Chart 4 — Top diseases
    ax4 = fig.add_subplot(gs[1, 1])
    if stats["by_disease"]:
        diseases = list(stats["by_disease"].keys())[:8]
        dcounts  = [stats["by_disease"][d] for d in diseases]
        bars4    = ax4.barh(diseases, dcounts, color="#FF5722", edgecolor="black")
        for bar, val in zip(bars4, dcounts):
            ax4.text(val + 0.05, bar.get_y() + bar.get_height()/2,
                    str(val), va="center", fontsize=9, fontweight="bold")
        ax4.set_title("Top Diseases", fontweight="bold")
        ax4.set_xlabel("Variant Count")

    plt.tight_layout()
    filename = "variant_statistics.png"
    plt.savefig(filename, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"\n   Chart saved as: {filename}")

# ─────────────────────────────────────────────
# DISPLAY VARIANTS
# ─────────────────────────────────────────────

def display_variants(variants, title="Variants"):
    if not variants:
        print("   No variants found!")
        return
    print(f"\n   {title} ({len(variants)} records):")
    print(f"   {'ID':<4} {'Chrom':<6} {'Pos':<10} {'RSID':<12} "
          f"{'Ref':<4} {'Alt':<4} {'Gene':<10} {'Disease':<20} {'Significance'}")
    print("   " + "-"*90)
    for v in variants:
        print(f"   {str(v[0]):<4} {str(v[1]):<6} {str(v[2]):<10} "
              f"{str(v[3] or 'N/A'):<12} {str(v[4]):<4} {str(v[5]):<4} "
              f"{str(v[6] or 'N/A'):<10} {str(v[7] or 'N/A'):<20} "
              f"{str(v[8] or 'Unknown')}")

# ─────────────────────────────────────────────
# LOAD SAMPLE DATA
# ─────────────────────────────────────────────

def load_sample_data():
    """Load realistic sample variants into database."""
    samples = [
        ("chr17", 41234470, "rs80357906", "A", "G", "BRCA1",
         "Breast cancer", "Pathogenic", 0.001, "BRCA1 founder mutation"),
        ("chr17", 41245237, "rs28897696", "G", "A", "BRCA1",
         "Breast cancer", "Likely pathogenic", 0.002, "Splice site variant"),
        ("chr13", 32315086, "rs80358867", "C", "T", "BRCA2",
         "Breast and ovarian cancer", "Pathogenic", 0.0005, "Nonsense mutation"),
        ("chr13", 32340300, "rs766173",   "G", "A", "BRCA2",
         "Breast cancer", "Benign", 0.05, "Common polymorphism"),
        ("chr12", 25398284, "rs121913529","C", "A", "KRAS",
         "Colorectal cancer", "Pathogenic", 0.003, "KRAS G12C mutation"),
        ("chr7",  55249071, "rs121434568","C", "T", "EGFR",
         "Lung cancer", "Pathogenic", 0.01, "EGFR exon 19 deletion"),
        ("chr17", 7577538,  "rs28934578", "C", "T", "TP53",
         "Multiple cancers", "Pathogenic", 0.002, "TP53 hotspot mutation"),
        ("chr9",  107545497,"rs193922376","G", "A", "TSC1",
         "Tuberous sclerosis", "Pathogenic", 0.0001, "Loss of function"),
        ("chr3",  10183752, "rs1800462",  "C", "T", "VHL",
         "Von Hippel-Lindau disease", "Likely pathogenic", 0.001, "VHL syndrome"),
        ("chr1",  11796321, "rs1801133",  "G", "A", "MTHFR",
         "Cardiovascular disease", "Likely benign", 0.35, "Common variant C677T"),
        ("chr1",  11796321, "rs1801131",  "T", "G", "MTHFR",
         "Neural tube defects", "Uncertain significance", 0.28, "A1298C variant"),
        ("chr22", 19963748, "rs4680",     "G", "A", "COMT",
         "Psychiatric disorders", "Uncertain significance", 0.5, "Val158Met"),
        ("chrX",  153296777,"rs5952223",  "T", "C", "F8",
         "Hemophilia A", "Pathogenic", 0.0001, "Factor VIII variant"),
        ("chr11", 5246696,  "rs334",      "A", "T", "HBB",
         "Sickle cell anemia", "Pathogenic", 0.04, "HbS mutation"),
        ("chr7",  117548628,"rs113993960","CTT", "C", "CFTR",
         "Cystic fibrosis", "Pathogenic", 0.02, "F508del most common CF mutation"),
    ]

    count = 0
    for s in samples:
        add_variant(*s)
        count += 1
    return count

# ─────────────────────────────────────────────
# MAIN MENU
# ─────────────────────────────────────────────

def show_menu():
    print("\n" + "="*55)
    print("  GENOMIC VARIANT DATABASE")
    print("="*55)
    stats = get_statistics()
    print(f"  Total variants in database: {stats['total']}")
    print("="*55)
    print("  1. View all variants")
    print("  2. Add a new variant")
    print("  3. Search variants")
    print("  4. Filter variants")
    print("  5. Delete a variant")
    print("  6. Import VCF file")
    print("  7. Load sample data")
    print("  8. Export to CSV")
    print("  9. Visualize statistics")
    print("  0. Exit")
    print("="*55)

if __name__ == "__main__":
    print("\n" + "="*55)
    print("    Genomic Variant Database")
    print("    Author: Padma Shree | Phase 2 - Project 4")
    print("="*55)

    create_database()

    while True:
        show_menu()
        choice = input("\nEnter choice: ").strip()

        if choice == "1":
            variants = search_variants()
            display_variants(variants, "All Variants")

        elif choice == "2":
            print("\n--- Add New Variant ---")
            chrom  = input("Chromosome (e.g. chr1): ").strip()
            pos    = int(input("Position: ").strip())
            rsid   = input("RSID (e.g. rs1234567): ").strip()
            ref    = input("Reference allele: ").strip().upper()
            alt    = input("Alternate allele: ").strip().upper()
            gene   = input("Gene name: ").strip()
            disease = input("Associated disease: ").strip()
            print("Significance options: Pathogenic / Likely pathogenic / Benign / Likely benign / Uncertain significance")
            sig    = input("Clinical significance: ").strip()
            freq   = float(input("Population frequency (0-1): ").strip())
            notes  = input("Notes: ").strip()
            vid    = add_variant(chrom, pos, rsid, ref, alt,
                                gene, disease, sig, freq, notes)
            print(f"\n   Variant added successfully! ID: {vid}")

        elif choice == "3":
            print("\n--- Search Variants ---")
            print("Search by: 1.Gene  2.Disease  3.Chrom  4.RSID")
            field_choice = input("Choose field (1/2/3/4): ").strip()
            fields = {"1": "gene", "2": "disease", "3": "chrom", "4": "rsid"}
            field  = fields.get(field_choice, "gene")
            query  = input(f"Enter search term: ").strip()
            results = search_variants(query, field)
            display_variants(results, f"Search Results for '{query}'")

        elif choice == "4":
            print("\n--- Filter Variants ---")
            print("1. By clinical significance")
            print("2. By chromosome")
            print("3. By frequency range")
            f_choice = input("Choose filter (1/2/3): ").strip()
            if f_choice == "1":
                print("Options: Pathogenic / Likely pathogenic / Benign / Likely benign / Uncertain significance / Unknown")
                sig     = input("Significance: ").strip()
                results = filter_variants(significance=sig)
                display_variants(results, f"Filtered by: {sig}")
            elif f_choice == "2":
                chrom   = input("Chromosome (e.g. chr17): ").strip()
                results = filter_variants(chrom=chrom)
                display_variants(results, f"Filtered by: {chrom}")
            elif f_choice == "3":
                min_f   = float(input("Min frequency (0-1): ").strip())
                max_f   = float(input("Max frequency (0-1): ").strip())
                results = filter_variants(min_freq=min_f, max_freq=max_f)
                display_variants(results, f"Filtered by frequency {min_f}-{max_f}")

        elif choice == "5":
            vid = int(input("Enter variant ID to delete: ").strip())
            if delete_variant(vid):
                print(f"   Variant {vid} deleted successfully!")
            else:
                print(f"   Variant {vid} not found!")

        elif choice == "6":
            print("\n--- Import VCF File ---")
            print("1. Use sample VCF (auto-created)")
            print("2. Enter path to existing VCF file")
            vcf_choice = input("Choice (1/2): ").strip()
            if vcf_choice == "1":
                filepath = create_sample_vcf()
            else:
                filepath = input("Enter VCF file path: ").strip()
            count = import_vcf(filepath)
            print(f"   Successfully imported {count} variants!")

        elif choice == "7":
            count = load_sample_data()
            print(f"\n   Loaded {count} sample variants!")
            print("   Includes real variants from BRCA1, BRCA2, KRAS, TP53, CFTR and more!")

        elif choice == "8":
            variants = search_variants()
            if variants:
                filename = export_to_csv(variants)
                print(f"   Exported successfully!")
            else:
                print("   No variants to export!")

        elif choice == "9":
            print("\n   Generating statistics charts...")
            visualize_variants()

        elif choice == "0":
            print("\n   Thank you Paddu! Database saved! 🧬")
            break
        else:
            print("   Invalid choice! Please try again.")
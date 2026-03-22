#!/usr/bin/env python3

import sys
import sqlite3
import csv
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats
import numpy as np
from pathlib import Path


# Part 2 Functions

def calculate_cell_frequencies(db_path):
    """
    Calculate total cell counts and relative frequencies for each sample
    Return simple list (for Part 2) and DataFrame (for Part 3)
    """
    
    conn = sqlite3.connect(db_path)
    
    # Query to get all samples with their cell counts and metadata
    query = """
    SELECT 
        s.sample_name,
        s.subject_id,
        s.response,
        s.time_from_treatment_start,
        s.b_cell,
        s.cd8_t_cell,
        s.cd4_t_cell,
        s.nk_cell,
        s.monocyte,
        c.condition_name,
        t.treatment_name,
        st.sample_type_name
    FROM samples s
    JOIN subjects sub ON s.subject_id = sub.subject_id
    JOIN conditions c ON sub.condition_id = c.condition_id
    JOIN treatments t ON s.treatment_id = t.treatment_id
    JOIN sample_types st ON s.sample_type_id = st.sample_type_id
    ORDER BY s.sample_name
    """
    
    df = pd.read_sql_query(query, conn)
    conn.close()
    
    if df.empty:
        return None, None, None
    
    # Define cell populations and their display names
    cell_populations = ['b_cell', 'cd8_t_cell', 'cd4_t_cell', 'nk_cell', 'monocyte']
    population_names = ['B Cells', 'CD8+ T Cells', 'CD4+ T Cells', 'NK Cells', 'Monocytes']
    
    # Create mapping from display name to actual column name
    name_to_column = {
        'B Cells': 'b_cell',
        'CD8+ T Cells': 'cd8_t_cell',
        'CD4+ T Cells': 'cd4_t_cell',
        'NK Cells': 'nk_cell',
        'Monocytes': 'monocyte'
    }
    
    # Calculate total cells and percentages
    df['total_cells'] = df[cell_populations].sum(axis=1)
    
    for pop, name in zip(cell_populations, population_names):
        df[f'{name}_pct'] = (df[pop] / df['total_cells'] * 100).round(2)
    
    # Create simple list format for Part 2 display
    simple_results = []
    for _, row in df.iterrows():
        for name in population_names:
            # Get the actual column name for the count
            col_name = name_to_column[name]
            
            simple_results.append({
                'sample': row['sample_name'],
                'total_count': row['total_cells'],
                'population': name,
                'count': row[col_name],
                'percentage': row[f'{name}_pct']
            })
    
    # Create long format DataFrame for Part 3 analysis
    df_long = df.melt(
        id_vars=['sample_name', 'subject_id', 'response', 'time_from_treatment_start', 
                 'total_cells', 'condition_name', 'treatment_name', 'sample_type_name'],
        value_vars=[f'{name}_pct' for name in population_names],
        var_name='population',
        value_name='percentage'
    )
    df_long['population'] = df_long['population'].str.replace('_pct', '')
    
    return simple_results, df, df_long


def save_frequency_table(simple_results, output_dir):
    """Save frequency table to CSV"""
    output_path = output_dir / 'cell_frequencies.csv'
    with open(output_path, 'w', newline='') as csvfile:
        fieldnames = ['sample', 'total_count', 'population', 'count', 'percentage']
        writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(simple_results)


def filter_for_response_analysis(df_long):
    """
    Filter the pre-calculated data for response analysis

    """
    
    filtered = df_long[
        (df_long['condition_name'] == 'melanoma') &
        (df_long['treatment_name'] == 'miraclib') &
        (df_long['sample_type_name'] == 'PBMC') &
        (df_long['response'].isin(['yes', 'no']))
    ].copy()
    
    return filtered


def create_response_boxplots(df_filtered, output_dir):
    """Create boxplots comparing responders vs non-responders"""
    
    cell_populations = df_filtered['population'].unique()
    
    n_plots = len(cell_populations)
    n_cols = 3
    n_rows = (n_plots + n_cols - 1) // n_cols
    
    fig, axes = plt.subplots(n_rows, n_cols, figsize=(15, 5 * n_rows))
    axes = axes.flatten() if n_rows > 1 else [axes]
    
    
    for i, pop in enumerate(cell_populations):
        ax = axes[i]
        pop_data = df_filtered[df_filtered['population'] == pop]
        
        # Create boxplot
        sns.boxplot(data=pop_data, x='response', y='percentage', ax=ax, hue='response', legend=False)
        
        # Add individual points
        sns.stripplot(data=pop_data, x='response', y='percentage', ax=ax,
                     color='black', alpha=0.5, size=2, jitter=0.2)
        
        ax.set_title(f'{pop}', fontsize=12, fontweight='bold')
        ax.set_xlabel('Response', fontsize=10)
        ax.set_ylabel('Relative Frequency (%)', fontsize=10)
        ax.set_xticks([0, 1])
        ax.set_xticklabels(['Non-responders', 'Responders'])

        # Add significance stars 
        resp_data = pop_data[pop_data['response'] == 'yes']['percentage']
        nonresp_data = pop_data[pop_data['response'] == 'no']['percentage']
        
        if len(resp_data) > 1 and len(nonresp_data) > 1:
            stat, p_value = stats.mannwhitneyu(resp_data, nonresp_data, alternative='two-sided')
            
            # Determine significance stars
            if p_value < 0.001:
                sig = '***'
            elif p_value < 0.01:
                sig = '**'
            elif p_value < 0.05:
                sig = '*'
            else:
                sig = 'ns'
            
            # Only add to plot if significant
            if sig != 'ns':
                y_max = max(pop_data['percentage'].max(), resp_data.max(), nonresp_data.max())
                ax.text(0.5, y_max * 0.96, f'p = {sig}', 
                       ha='center', fontsize=12,
                       bbox=dict(boxstyle='round,pad=0.25', facecolor='white', alpha=0.3))

        for i in range(len(cell_populations), len(axes)):
            axes[i].set_visible(False)

        plot_path = output_dir / 'response_comparison_boxplots.png'
        plt.savefig(plot_path, dpi=300, bbox_inches='tight')

# Part 4 functions

def query_baseline_data(db_path):
    """
    Query database for baseline melanoma PBMC samples from miraclib-treated patients
    Includes project information, response, and gender data
    """
    
    conn = sqlite3.connect(db_path)
    
    query = """
    SELECT 
        s.sample_name,
        s.subject_id,
        s.response,
        s.time_from_treatment_start,
        p.project_name,
        sub.sex,
        sub.age,
        c.condition_name,
        t.treatment_name,
        st.sample_type_name
    FROM samples s
    JOIN subjects sub ON s.subject_id = sub.subject_id
    JOIN projects p ON s.project_id = p.project_id
    JOIN conditions c ON sub.condition_id = c.condition_id
    JOIN treatments t ON s.treatment_id = t.treatment_id
    JOIN sample_types st ON s.sample_type_id = st.sample_type_id
    WHERE c.condition_name = 'melanoma'
        AND t.treatment_name = 'miraclib'
        AND st.sample_type_name = 'PBMC'
        AND s.time_from_treatment_start = 0
        AND s.response IN ('yes', 'no')
    ORDER BY p.project_name, s.subject_id
    """
    
    baseline_df = pd.read_sql_query(query, conn)
    conn.close()
    
    return baseline_df

def data_subset_analysis(baseline_df, output_dir):
     # How many samples from each project
     project_counts = baseline_df['project_name'].value_counts()

     with open(output_dir / 'project_sample_counts.csv', 'w') as f:
        f.write("project,samples\n")
        for project, count in project_counts.items():
            f.write(f"{project},{count}\n")
            print(f"{project}: {count} samples")
    
    # How many subjects were responders/non-responders 
     unique_subjects = baseline_df.drop_duplicates(subset=['subject_id'])[['subject_id', 'response']]
     response_counts = unique_subjects['response'].value_counts()
     with open(output_dir / 'response_subject_counts.csv', 'w') as f:
        f.write("response,subjects\n")
        for response, count in response_counts.items():
            f.write(f"{response},{count}\n")
            print(f" {response}: {count} subjects")

    # How many subjects were males/females
     unique_subjects_gender = baseline_df.drop_duplicates(subset=['subject_id'])[['subject_id', 'sex']]
     gender_counts = unique_subjects_gender['sex'].value_counts()
     with open(output_dir / 'gender_subject_counts.csv', 'w') as f:
         f.write("gender,subjects\n")
         for gender, count in gender_counts.items():
             f.write(f"{gender},{count}\n")
             print(f" {gender}: {count} subjects")

# b cell question 

def query_baseline_data_for_b_cell_PBMC(db_path):
    """
    Query database for baseline melanoma PBMC samples from miraclib-treated patients
    Includes project information, response, gender, and, cell counts
    """
    
    conn = sqlite3.connect(db_path)
    
    query = """
    SELECT 
        s.sample_name,
        s.subject_id,
        s.response,
        s.time_from_treatment_start,
        p.project_name,
        sub.sex,
        sub.age,
        s.b_cell,                                   
        c.condition_name,
        t.treatment_name,
        st.sample_type_name
    FROM samples s
    JOIN subjects sub ON s.subject_id = sub.subject_id
    JOIN projects p ON s.project_id = p.project_id
    JOIN conditions c ON sub.condition_id = c.condition_id
    JOIN treatments t ON s.treatment_id = t.treatment_id
    JOIN sample_types st ON s.sample_type_id = st.sample_type_id
    WHERE c.condition_name = 'melanoma'
        AND t.treatment_name = 'miraclib'
        AND st.sample_type_name = 'PBMC'
        AND s.time_from_treatment_start = 0
        AND s.response IN ('yes', 'no')
    ORDER BY p.project_name, s.subject_id
    """
    
    df = pd.read_sql_query(query, conn)
    conn.close()
    
    return df

def query_baseline_data_for_b_cell_all(db_path):
    """
    Query database for baseline melanoma PBMC samples from miraclib-treated patients
    Includes project information, response, gender, and, cell counts
    """
    
    conn = sqlite3.connect(db_path)
    
    query = """
    SELECT 
        s.sample_name,
        s.subject_id,
        s.response,
        s.time_from_treatment_start,
        p.project_name,
        sub.sex,
        sub.age,
        s.b_cell,                                   
        c.condition_name,
        t.treatment_name,
        st.sample_type_name
    FROM samples s
    JOIN subjects sub ON s.subject_id = sub.subject_id
    JOIN projects p ON s.project_id = p.project_id
    JOIN conditions c ON sub.condition_id = c.condition_id
    JOIN treatments t ON s.treatment_id = t.treatment_id
    JOIN sample_types st ON s.sample_type_id = st.sample_type_id
    WHERE c.condition_name = 'melanoma'
        AND t.treatment_name = 'miraclib'
        AND s.time_from_treatment_start = 0
        AND s.response IN ('yes', 'no')
    ORDER BY p.project_name, s.subject_id
    """
    
    df = pd.read_sql_query(query, conn)
    conn.close()
    
    return df

def answer_b_cell_question(baseline_b_cell_df):
    """
    Answer: Considering Melanoma males, what is the average number of B cells 
    for responders at time=0?
    """
    
    # Filter: Melanoma (already filtered) PBMC (already filtered), males, responders, baseline (time=0 already filtered)
    male_responders = baseline_b_cell_df[
        (baseline_b_cell_df['sex'] == 'M') & 
        (baseline_b_cell_df['response'] == 'yes')
    ]
    
    #Fet unique subjects
    unique_subjects = male_responders.drop_duplicates(subset=['subject_id'])
    
    # Calculate average B cells
    avg_b_cells = unique_subjects['b_cell'].mean()
    rounded_avg_b_cells = round(avg_b_cells, 2)
    
    return rounded_avg_b_cells






if __name__ == "__main__":
    
    # Define paths
    script_dir = Path(__file__).parent
    db_path = script_dir / "cell_counts.db"
    output_dir = script_dir / "analysis_output"
    
    # Create output directory
    output_dir.mkdir(exist_ok=True)
    
    # Check if database exists
    if not db_path.exists():
        print(f"Error: Database not found at {db_path}")
        sys.exit(1)
    
    try:
        simple_results, df_raw, df_long = calculate_cell_frequencies(db_path)
        
        if simple_results:
            
            # Save to CSV
            save_frequency_table(simple_results, output_dir)

        else:
            print("No data found in database")
            sys.exit(1)
            
    except Exception as e:
        print(f"Error in Part 2: {e}")
        sys.exit(1)
    

    # Part 3
    try:
            # Filter the pre-calculated data
            df_filtered = filter_for_response_analysis(df_long)
            create_response_boxplots(df_filtered, output_dir)

    except Exception as e:
        print(f"Error in Part 3: {e}")

    # Part 4

    try:

        baseline_df = query_baseline_data(db_path)
        baseline_df.to_csv(output_dir / 'baseline.csv')
        project_counts = data_subset_analysis(baseline_df, output_dir)

    except Exception as e:
        print(f" Error in Part 4: {e}")

    # B cell query

    # Check if database exists
    if not db_path.exists():
        print(f"Error: Database not found at {db_path}")
        sys.exit(1)
    
    try:
        # PBMC only
        b_cell_pbmc = query_baseline_data_for_b_cell_PBMC(db_path)
        b_cell_pbmc.to_csv(output_dir /'b_cell_PBMC.csv')
        result_b_cell_pbmc = answer_b_cell_question(b_cell_pbmc)
        
        # PBMC and WB (all sample types)
        b_cell_all = query_baseline_data_for_b_cell_all(db_path)
        b_cell_all.to_csv(output_dir /'b_cell_PBMC_WB.csv')
        result_b_cell_all = answer_b_cell_question(b_cell_all)

        print(f"B cell answer for PBMC ONLY, {result_b_cell_pbmc}")
        print(f"B cell answer for PBMC AND WB, {result_b_cell_all}")

    except Exception as e:
        print(f"Error in B cell query")
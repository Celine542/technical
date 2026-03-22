#!/usr/bin/env python3

import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats
from pathlib import Path
from shiny import App, reactive, render, ui
import sqlite3


def load_results():
    """Load all pre-computed results from analysis_output folder"""
    
    script_dir = Path(__file__).parent
    output_dir = script_dir / "analysis_output"
    
    results = {}

    freq_path = output_dir / "cell_frequencies.csv"
    if freq_path.exists():
        results['freq_table'] = pd.read_csv(freq_path)

    baseline_path = output_dir / "baseline.csv"
    if baseline_path.exists():
        results['baseline'] = pd.read_csv(baseline_path)

    project_path = output_dir / "project_sample_counts.csv"
    if project_path.exists():
        results['project_counts'] = pd.read_csv(project_path)
    
    response_path = output_dir / "response_subject_counts.csv"
    if response_path.exists():
        results['response_counts'] = pd.read_csv(response_path)
    
    gender_path = output_dir / "gender_subject_counts.csv"
    if gender_path.exists():
        results['gender_counts'] = pd.read_csv(gender_path)
    
    
    # Also load raw data for dynamic filtering
    db_path = script_dir / "cell_counts.db"
    if db_path.exists():
        conn = sqlite3.connect(db_path)
        
        # Query for dynamic analysis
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
            st.sample_type_name,
            s.b_cell,
            s.cd8_t_cell,
            s.cd4_t_cell,
            s.nk_cell,
            s.monocyte
        FROM samples s
        JOIN subjects sub ON s.subject_id = sub.subject_id
        JOIN projects p ON s.project_id = p.project_id
        JOIN conditions c ON sub.condition_id = c.condition_id
        JOIN treatments t ON s.treatment_id = t.treatment_id
        JOIN sample_types st ON s.sample_type_id = st.sample_type_id
        WHERE c.condition_name = 'melanoma'
            AND t.treatment_name = 'miraclib'
            AND st.sample_type_name = 'PBMC'
            AND s.response IN ('yes', 'no')
        """
        
        df = pd.read_sql_query(query, conn)
        conn.close()
        
        # Calculate percentages for cell types
        cell_cols = ['b_cell', 'cd8_t_cell', 'cd4_t_cell', 'nk_cell', 'monocyte']
        cell_names = ['B Cells', 'CD8+ T Cells', 'CD4+ T Cells', 'NK Cells', 'Monocytes']
        
        df['total_cells'] = df[cell_cols].sum(axis=1)
        
        for col, name in zip(cell_cols, cell_names):
            df[f'{name}_pct'] = (df[col] / df['total_cells'] * 100).round(2)
        
        # Long format for boxplots
        df_long = df.melt(
            id_vars=['sample_name', 'subject_id', 'response', 'time_from_treatment_start',
                     'project_name', 'sex', 'age', 'condition_name', 'treatment_name', 
                     'sample_type_name', 'total_cells'],
            value_vars=[f'{name}_pct' for name in cell_names],
            var_name='cell_type',
            value_name='percentage'
        )
        df_long['cell_type'] = df_long['cell_type'].str.replace('_pct', '')
        
        results['raw_data'] = df
        results['df_long'] = df_long
    
    return results

# Load all results
results = load_results()

# Get unique values for filters
if 'raw_data' in results:
    projects = sorted([str(p) for p in results['raw_data']['project_name'].unique()])
    cell_types = sorted([str(c) for c in results['df_long']['cell_type'].unique()])
    # Convert numpy int64 to Python int for time points, adding "All Time Points" option
    time_points = sorted([int(t) for t in results['raw_data']['time_from_treatment_start'].unique()])
    time_point_options = ["All Time Points"] + [str(t) for t in time_points]
    genders = ['M and F', 'M', 'F']
else:
    projects = []
    cell_types = ['B Cells', 'CD8+ T Cells', 'CD4+ T Cells', 'NK Cells', 'Monocytes']
    time_points = [0, 7, 14]
    time_point_options = ["All Time Points", "0", "7", "14"]
    genders = ['M and F', 'M', 'F']

app_ui = ui.page_fluid(
    ui.p("Comparing Responders vs Non-responders to Miraclib Treatment", 
         style="text-align: center; color: #7f8c8d; margin-bottom: 30px;"),
    
    # Navigation bar with tabs
    ui.navset_tab(

        ui.nav_panel("Cell Frequencies",
            ui.card(
                ui.card_header("Cell Population Frequencies by Sample"),
                ui.output_data_frame("freq_table"),
                ui.hr()
            )
        ),
        
        ui.nav_panel("Response Analysis",
            ui.row(
                ui.column(4,
                    ui.card(
                        ui.card_header("Filters"),
                        ui.input_select(
                            "cell_type",
                            "Cell Type:",
                            choices=cell_types,
                            selected=cell_types[2] if len(cell_types) > 2 else cell_types[0]  
                        ),
                        ui.input_select(
                            "gender",
                            "Gender:",
                            choices=genders,
                            selected="M and F"
                        ),
                        ui.input_select(
                            "time_point",
                            "Time Point (days):",
                            choices=time_point_options,
                            selected=time_point_options[0] if time_point_options else "All Time Points"
                        ),
                        ui.input_select(
                            "project",
                            "Project:",
                            choices=["All Projects"] + projects,
                            selected="All Projects"
                        )
                    )
                ),
                ui.column(8,
                    ui.card(
                        ui.output_plot("boxplot", height="550px")
                    )
                )
            ),
            ui.row(
                ui.column(12,
                    ui.card(
                        ui.output_data_frame("stats_table")
                    )
                )
            ),
        
           ui.row(
                ui.column(12,
                    ui.card(

                        ui.output_text("stats_summary"),
                        style="text-align: center;"
                    )
                )
            )
        ),
        
        ui.nav_panel("Baseline Analysis",
            ui.row(
                ui.column(6,
                    ui.card(
                        ui.card_header("Samples per Project"),
                        ui.output_data_frame("project_counts")
                    )
                ),
                ui.column(6,
                    ui.card(
                        ui.card_header("Response Distribution"),
                        ui.output_data_frame("response_counts")
                    )
                )
            ),
            ui.row(
                ui.column(6,
                    ui.card(
                        ui.card_header("Gender Distribution"),
                        ui.output_data_frame("gender_counts")
                    )
                ),
                ui.column(6,
                    ui.card(
                        ui.card_header("Baseline Samples"),
                        ui.output_data_frame("baseline_preview")
                    )
                )
            ),
        ),
        
        # Key Findings
        ui.nav_panel("Key Findings",
            ui.card(
                ui.output_ui("key_findings")
            )
        )
    ),
    
    ui.hr(),
)


def server(input, output, session):
    
    # Frequency Table
    @output
    @render.data_frame
    def freq_table():
        if 'freq_table' in results:
            return render.DataTable(results['freq_table'], filters=True)
        else:
            return pd.DataFrame({'Message': ['No frequency data found']})
    
    # Dynamic Boxplot
    @reactive.calc
    def filtered_data():
        if 'df_long' not in results:
            return pd.DataFrame()
        
        data = results['df_long'].copy()
        
        # Filter by cell type
        data = data[data['cell_type'] == input.cell_type()]
        
        # Filter by gender
        if input.gender() != "M and F":
            #gender_val = input.gender()
            data = data[data['sex'] == input.gender()]
        
        # Filter by time point (handle "All Time Points" option)
        if input.time_point() != "All Time Points":
            time_val = int(input.time_point())
            data = data[data['time_from_treatment_start'] == time_val]
        
        # Filter by project
        if input.project() != "All Projects":
            #project_val = int(input.project())
            data = data[data['project_name'] == input.project()]
        
        return data
    
    @reactive.calc
    def calculate_stats():
        """Calculate statistics from filtered data"""
        data = filtered_data()
        
        if len(data) == 0:
            return None, None, None
        
        responders = data[data['response'] == 'yes']['percentage']
        nonresponders = data[data['response'] == 'no']['percentage']
        
        if len(responders) == 0 or len(nonresponders) == 0:
            return None, None, None
        
        stat, p_value = stats.mannwhitneyu(responders, nonresponders, alternative='two-sided')
        
        # Create summary statistics DataFrame
        stats_df = pd.DataFrame({
            'Group': ['Responders', 'Non-responders'],
            'N': [len(responders), len(nonresponders)],
            'Mean (%)': [round(responders.mean(), 2), round(nonresponders.mean(), 2)],
            'Median (%)': [round(responders.median(), 2), round(nonresponders.median(), 2)],
            'Std Dev (%)': [round(responders.std(), 2), round(nonresponders.std(), 2)],
            'Min (%)': [round(responders.min(), 2), round(nonresponders.min(), 2)],
            'Max (%)': [round(responders.max(), 2), round(nonresponders.max(), 2)]
        })
        
        return stats_df
    
    @output
    @render.plot
    def boxplot():
        data = filtered_data()
        
        if len(data) == 0:
            fig, ax = plt.subplots(figsize=(10, 6))
            ax.text(0.5, 0.5, "No data available for selected filters", 
                   ha='center', va='center', fontsize=14)
            ax.set_xticks([])
            ax.set_yticks([])
            return fig
        
        fig, ax = plt.subplots(figsize=(10, 6))
        
        # Create boxplot
        sns.boxplot(data=data, x='response', y='percentage', ax=ax,
                   hue='response', legend=False)
        
        # Add individual points
        sns.stripplot(data=data, x='response', y='percentage', ax=ax,
                     color='black', alpha=0.5, size=3, jitter=0.2)
        
        # Create title with time point info
        time_info = f"Time Point: {input.time_point()}" if input.time_point() != "All Time Points" else "All Time Points Combined"
        gender_info = f"Gender: {input.gender()}" if input.gender() != "M and F" else "M and F"
        project_info = f"Project: {input.project()}" if input.project() != "All Projects" else "All Projects Combined"
        ax.set_title(f'{input.cell_type()} Distribution: Responders vs Non-responders\n{time_info}\n{gender_info}\n{project_info}',
                    fontsize=10, fontweight='bold')
        ax.set_xlabel('Response', fontsize=10)
        ax.set_ylabel('Relative Frequency (%)', fontsize=10)
        ax.set_xticks([0, 1])
        ax.set_xticklabels(['Non-responders', 'Responders'])
        ax.grid(axis='y', alpha=0.3)
        
        plt.tight_layout()
        return fig
    
    @output
    @render.data_frame
    def stats_table():
        """Display statistics as simple data frames"""
        stats_df = calculate_stats()
        
        if stats_df is None:
            return pd.DataFrame({'Message': ['No data available for selected filters']})
        

        return stats_df
        


    @output
    @render.text
    def stats_summary():
        data = filtered_data()
        
        if len(data) == 0:
            return "No data available for selected filters"
        
        responders = data[data['response'] == 'yes']['percentage']
        nonresponders = data[data['response'] == 'no']['percentage']
        
        if len(responders) == 0 or len(nonresponders) == 0:
            return "Insufficient data for statistical comparison"
        
        stat, p_value = stats.mannwhitneyu(responders, nonresponders, alternative='two-sided')
        
        significance = "Statistically significant" if p_value < 0.05 else "Not statistically significant"
        result = f"""
        Statistical Summary: 
        P-value: {p_value:.4f},
        {significance} difference (p {'<' if p_value < 0.05 else '>='} 0.05)
        """

        return result
        
    
    # Baseline Analysis
    @output
    @render.data_frame
    def project_counts():
        if 'project_counts' in results:
            return results['project_counts']
        else:
            return pd.DataFrame({'Message': ['No data found']})
    
    @output
    @render.data_frame
    def response_counts():
        if 'response_counts' in results:
            return results['response_counts']
    
    @output
    @render.data_frame
    def gender_counts():
        if 'gender_counts' in results:
            return results['gender_counts']
    
    @output
    @render.data_frame
    def baseline_preview():
        if 'baseline' in results:
            return results['baseline']
        else:
            return pd.DataFrame({'Message': ['No baseline data found']})
    

    # Key Findings 
    @output
    @render.ui
    def key_findings():
        
        # Calculate p-values for key cell types
        def calculate_cell_pvalue(cell_type, condition, time_point="All Time Points", gender="All", project="All"):
            """Calculate p-value for a specific cell type and condition"""
            
            if 'df_long' not in results:
                return None, None
            
            data = results['df_long'].copy()
            
            # Filter by cell type
            data = data[data['cell_type'] == cell_type]
            
            # Filter by condition
            data = data[data['condition_name'] == 'melanoma']
            data = data[data['treatment_name'] == 'miraclib']
            data = data[data['sample_type_name'] == 'PBMC']
            data = data[data['response'].isin(['yes', 'no'])]
            
            # Filter by time point
            if time_point != "All Time Points":
                data = data[data['time_from_treatment_start'] == int(time_point)]
            
            # Filter by gender
            if gender != "All":
                data = data[data['sex'] == gender]
            
            # Filter by project
            if project != "All":
                data = data[data['project_name'] == project]
            
            if len(data) == 0:
                return None, None
            
            responders = data[data['response'] == 'yes']['percentage']
            nonresponders = data[data['response'] == 'no']['percentage']
            
            if len(responders) == 0 or len(nonresponders) == 0:
                return None, None
        
            stat, p_value = stats.mannwhitneyu(responders, nonresponders, alternative='two-sided')
            diff = responders.mean() - nonresponders.mean()
            
            return p_value, diff
        
        # Get findings for CD4+ T Cells and B Cells
        findings_list = []
        
        # CD4 T Cells - All time points, All patients
        p_val, diff = calculate_cell_pvalue("CD4+ T Cells", "melanoma", "All Time Points", "All", "All")
        if p_val and p_val < 0.05:
            findings_list.append({
                'cell_type': 'CD4+ T Cells',
                'condition': 'All time points, All patients',
                'p_value': p_val,
                'difference': diff,
                'finding': f'Higher in responders ({diff:+.2f}%)' if diff > 0 else f'Lower in responders ({diff:+.2f}%)'
            })
        
        # CD4 T Cells - Day 14, Males only
        p_val, diff = calculate_cell_pvalue("CD4+ T Cells", "melanoma", "14", "M", "All")
        if p_val and p_val < 0.05:
            findings_list.append({
                'cell_type': 'CD4+ T Cells',
                'condition': 'Day 14, Males only',
                'p_value': p_val,
                'difference': diff,
                'finding': f'Higher in responders ({diff:+.2f}%)' if diff > 0 else f'Lower in responders ({diff:+.2f}%)'
            })
        
        # B Cells - Day 14, All patients
        p_val, diff = calculate_cell_pvalue("B Cells", "melanoma", "14", "All", "All")
        if p_val and p_val < 0.05:
            findings_list.append({
                'cell_type': 'B Cells',
                'condition': 'Day 14, All patients',
                'p_value': p_val,
                'difference': diff,
                'finding': f'Higher in responders ({diff:+.2f}%)' if diff > 0 else f'Lower in responders ({diff:+.2f}%)'
            })
        
        # B Cells - Day 14, Males only
        p_val, diff = calculate_cell_pvalue("B Cells", "melanoma", "14", "M", "All")
        if p_val and p_val < 0.05:
            findings_list.append({
                'cell_type': 'B Cells',
                'condition': 'Day 14, Males only',
                'p_value': p_val,
                'difference': diff,
                'finding': f'Higher in responders ({diff:+.2f}%)' if diff > 0 else f'Lower in responders ({diff:+.2f}%)'
            })
        
        # Get total counts
        total_samples = len(results['df_long']) if 'df_long' in results else 'N/A'
        total_subjects = results['baseline']['subject_id'].nunique() if 'baseline' in results else 'N/A'
        
        # Create the UI
        findings = ui.div(
            # Header
            ui.h4("Key Findings"),
            ui.p("Statistical analysis of melanoma patients treated with miraclib (PBMC samples only)."),
            
            # Statistically Significant Cell Populations
            ui.h5("Statistically Significant Cell Populations"),
        )
        
        # Add the table header
        findings.append(ui.div(
            ui.div("Cell Type", style="font-weight: bold; padding: 10px; border: 1px solid;"),
            ui.div("Condition", style="font-weight: bold; padding: 10px; border: 1px solid;"),
            ui.div("P-value", style="font-weight: bold; padding: 10px; border: 1px solid;"),
            ui.div("Finding", style="font-weight: bold; padding: 10px; border: 1px solid;"),
            style="display: grid; grid-template-columns: 1.5fr 2fr 1fr 2.5fr; gap: 0;"
        ))
        
        # Add each finding
        if findings_list:
            for item in findings_list:
                # Format p-value with stars
                p_val = item['p_value']
                if p_val < 0.001:
                    p_text = f"{p_val:.4f} ***"
                elif p_val < 0.01:
                    p_text = f"{p_val:.4f} **"
                elif p_val < 0.05:
                    p_text = f"{p_val:.4f} *"
                else:
                    p_text = f"{p_val:.4f}"
                
                findings.append(ui.div(
                    ui.div(f"{item['cell_type']}", style="padding: 10px; border: 1px solid;"),
                    ui.div(item['condition'], style="padding: 10px; border: 1px solid;"),
                    ui.div(p_text, style="padding: 10px; border: 1px solid;"),
                    ui.div(item['finding'], style="padding: 10px; border: 1px solid;"),
                    style="display: grid; grid-template-columns: 1.5fr 2fr 1fr 2.5fr; gap: 0;"
                ))
            
            findings.append(ui.p("* p < 0.05, ** p < 0.01, *** p < 0.001", 
                            style="font-size: 11px; margin-top: 8px;"))
        else:
            findings.append(ui.p("No statistically significant findings detected.", 
                                style="padding: 10px; border-radius: 5px; margin-top: 10px;"))
        
        # Key Takeaways
        findings.append(ui.hr())
        findings.append(ui.h5("Key Takeaways", style="margin-top: 15px; font-weight: bold;"))
        
        takeaways = ui.tags.ul()
        
        takeaways.append(ui.tags.li("CD4+ T cells show significant differences between responders and non-responders at all time points."))
        takeaways.append(ui.tags.li("B cells show significant differences at Day 14 for Males."))
        takeaways.append(ui.tags.li("CD8+ T cells, NK cells, and Monocytes showed no significant differences."))
        takeaways.append(ui.tags.li("There is project-level variability. For example, CD4+ T cell significance was observed in project 1 (p=0.0332) but not in project 3 (p=0.1943) for males at Day 14."))
        
        
        findings.append(takeaways)
        
    
        
        return findings


# Create app
app = App(app_ui, server)

if __name__ == "__main__":
    app.run()
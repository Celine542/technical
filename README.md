Instructions to run code:
To run in GitHub Codespaces, create a new codespace and ensure Python and pip are installed. 
Run ‘make setup’ to install all dependencies listed in requirements.txt 
Run ‘make pipeline’ to run the data pipeline.
Run ‘make dashboard’ to start the Shiny dashboard.

To run step by step manually
# Install dependencies
python -m pip install -r requirements.txt
# Load data into database
python load_data.py
# Run analysis (Parts 2-4)
python analysis.py
# Start dashboard
shiny run dashboard.py --port 8000

Database explanation:
The database uses a normalized relational schema with six tables: ‘projects’, ‘conditions’, ‘sample_types’, ‘treatments’, ‘subjects’, and ‘samples’. For example, if a subject is male, that information is stored in the ‘subjects’ table instead of repeating that data for every one of their samples. This approach saves space and prevents errors/inconsistencies where the same person might accidentally have more than one gender, or other value, in dataset. 
To create relationships between the tables, foreign keys were used. In the database, the ‘samples’ table has the foreign key, ‘subject_id’, that points to the subject table. This ensures each sample is linked to the correct subject and prevents orphaned records. A sample for a subject that doesn’t exist cannot be added to the database. 
The database schema can be scaled efficiently. The lookup tables (‘projects’, ‘conditions’, ‘sample_types’, ‘treatments’) remain small even as the samples table grows to numerous rows.  Indexes on ‘subject_id’, ‘project_id’, and ‘time_from_treatment_start’ ensure queries like "find all samples from project X" run in milliseconds rather than minutes. 
This database structure lends itself well to a wide range of analysis. Examples of analysis, I would like to perform, would be multivariate analysis, time-tracking, and machine learning. For the multivariate analysis, it would be interesting to model how the multiple cell types predict treatment response while controlling for variables like age, sex, project, etc. With the ‘time_from_treatment_start’ column, it would be neat to build graphs showing how cell populations change over time, to detect early signals that separate responders from non-responder. Furthermore, with a clean, structured database, like this one, it lends itself well to machine learning models like random forest to build predictive tools from the data.  

Code structure explanation:
The project is split into three Python scripts: ‘load_data.py’, ‘analysis.py’, and ‘dashboard.py’. ‘load_data.py’, as the name suggests, loads the data from the provided CSV file and creates the database. The analysis script calculates the cell percentages (Part 2), creates boxplots comparing the responders versus non-responders (Part 3), and computes the data subset analysis (Part 4). All of the outputs from analysis.py are saved to the ‘analysis_output’ folder. ‘dashboard.py’ is a key script that loads the results from analysis.py and enable users to interactively visualize them using a Shiny app. A highlight of the Shiny app is that it allows users to filter by cell population, gender, timepoint, and project enabling them to dynamically explore the data between responders and non-responders with boxplots and statistics that update in real-time.

A link to the dashboard:
http://127.0.0.1:8000

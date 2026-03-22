#!/usr/bin/env python3

import sqlite3
import csv
import os
from pathlib import Path

def create_database():
    
    # Define database path
    db_path = Path(__file__).parent / "cell_counts.db"
    
    # Remove existing database if it exists
    if db_path.exists():
        os.remove(db_path)
    
    # Connect to database
    conn = sqlite3.connect(str(db_path))
    cursor = conn.cursor()

    # Create tables
    # Response can be NULL 
    cursor.executescript('''
        -- Projects table
        CREATE TABLE projects (
            project_id INTEGER PRIMARY KEY AUTOINCREMENT,
            project_name TEXT UNIQUE NOT NULL
        );
        
        -- Conditions table
        CREATE TABLE conditions (
            condition_id INTEGER PRIMARY KEY AUTOINCREMENT,
            condition_name TEXT UNIQUE NOT NULL
        );
        
        -- Sample types table
        CREATE TABLE sample_types (
            sample_type_id INTEGER PRIMARY KEY AUTOINCREMENT,
            sample_type_name TEXT UNIQUE NOT NULL
        );
        
        -- Treatments table
        CREATE TABLE treatments (
            treatment_id INTEGER PRIMARY KEY AUTOINCREMENT,
            treatment_name TEXT UNIQUE NOT NULL
        );
        
        -- Subjects table
        CREATE TABLE subjects (
            subject_id INTEGER PRIMARY KEY AUTOINCREMENT,
            subject_name TEXT UNIQUE NOT NULL,
            age INTEGER,
            sex TEXT CHECK(sex IN ('M', 'F')),
            condition_id INTEGER,
            FOREIGN KEY (condition_id) REFERENCES conditions(condition_id)
        );
        
        -- Samples table (main fact table) - MODIFIED: Removed CHECK constraint from response
        CREATE TABLE samples (
            sample_id INTEGER PRIMARY KEY AUTOINCREMENT,
            sample_name TEXT UNIQUE NOT NULL,
            project_id INTEGER NOT NULL,
            subject_id INTEGER NOT NULL,
            treatment_id INTEGER NOT NULL,
            sample_type_id INTEGER NOT NULL,
            time_from_treatment_start INTEGER,
            response TEXT,  -- Removed CHECK constraint to allow NULL/empty values
            b_cell INTEGER,
            cd8_t_cell INTEGER,
            cd4_t_cell INTEGER,
            nk_cell INTEGER,
            monocyte INTEGER,
            FOREIGN KEY (project_id) REFERENCES projects(project_id),
            FOREIGN KEY (subject_id) REFERENCES subjects(subject_id),
            FOREIGN KEY (treatment_id) REFERENCES treatments(treatment_id),
            FOREIGN KEY (sample_type_id) REFERENCES sample_types(sample_type_id)
        );
        
        -- Create indexes for better query performance
        CREATE INDEX idx_samples_subject ON samples(subject_id);
        CREATE INDEX idx_samples_project ON samples(project_id);
        CREATE INDEX idx_samples_treatment ON samples(treatment_id);
        CREATE INDEX idx_samples_time ON samples(time_from_treatment_start);
    ''')
    
    conn.commit()
    return conn

def get_or_create_lookup(cursor, table_name, id_column, name_column, name_value):
    """
    Get existing ID or create new record without gaps
    table_name: name of the table (e.g., 'projects')
    id_column: name of the ID column (e.g., 'project_id')
    name_column: name of the name column (e.g., 'project_name')
    name_value: value to look up/insert
    """
    # Try to get existing ID
    cursor.execute(f"""
        SELECT {id_column} 
        FROM {table_name} 
        WHERE {name_column} = ?
    """, (name_value,))
    
    result = cursor.fetchone()
    if result:
        return result[0]
    
    # Create new record
    cursor.execute(f"""
        INSERT INTO {table_name} ({name_column}) 
        VALUES (?)
    """, (name_value,))
    
    return cursor.lastrowid

def get_or_create_subject(cursor, subject_name, age, sex, condition_id):
    """Get existing subject ID or create new subject without gaps"""
    
    # Try to get existing subject
    cursor.execute(
        "SELECT subject_id FROM subjects WHERE subject_name = ?",
        (subject_name,)
    )
    result = cursor.fetchone()
    
    if result:
        return result[0]
    
    # Create new subject
    cursor.execute("""
        INSERT INTO subjects (subject_name, age, sex, condition_id) 
        VALUES (?, ?, ?, ?)
    """, (subject_name, age, sex, condition_id))
    
    return cursor.lastrowid

def load_csv_data(conn, csv_path):
    """Load data from CSV file into database"""
    
    cursor = conn.cursor()
    
    # Start a transaction
    cursor.execute("BEGIN TRANSACTION")
    
    # Read CSV file
    with open(csv_path, 'r') as file:
        csv_reader = csv.DictReader(file)
        
        row_count = 0
        empty_response_count = 0
        
        for row in csv_reader:
            row_count += 1
            try:
                # Clean row
                clean_row = {k.strip(): v.strip() if v else '' for k, v in row.items() if k}
                
                # Handle response
                response = clean_row['response'] if clean_row['response'] != '' else None
                if response is None:
                    empty_response_count += 1
                
                # Get or create lookup values
                project_id = get_or_create_lookup(
                    cursor, 'projects', 'project_id', 'project_name', clean_row['project']
                )
                condition_id = get_or_create_lookup(
                    cursor, 'conditions', 'condition_id', 'condition_name', clean_row['condition']
                )
                sample_type_id = get_or_create_lookup(
                    cursor, 'sample_types', 'sample_type_id', 'sample_type_name', clean_row['sample_type']
                )
                treatment_id = get_or_create_lookup(
                    cursor, 'treatments', 'treatment_id', 'treatment_name', clean_row['treatment']
                )
                
                # Get or create subject
                subject_id = get_or_create_subject(
                    cursor, clean_row['subject'], clean_row['age'], clean_row['sex'], condition_id
                )
                
                # Insert sample
                cursor.execute("""
                    INSERT INTO samples 
                    (sample_name, project_id, subject_id, treatment_id, 
                     sample_type_id, time_from_treatment_start, response,
                     b_cell, cd8_t_cell, cd4_t_cell, nk_cell, monocyte)
                    VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
                """, (
                    clean_row['sample'], project_id, subject_id, treatment_id,
                    sample_type_id, clean_row['time_from_treatment_start'], response,
                    clean_row['b_cell'], clean_row['cd8_t_cell'], clean_row['cd4_t_cell'], 
                    clean_row['nk_cell'], clean_row['monocyte']
                ))
                
            except Exception as e:
                print(f"Error in row {row_count}: {e}")
                cursor.execute("ROLLBACK")  
                raise
    
    # Commit all changes
    conn.commit() 
    

def main():
    """Create database and load data"""
    
    # Define paths
    script_dir = Path(__file__).parent
    csv_path = script_dir / "cell-count.csv"
    
    # Check if CSV file exists
    if not csv_path.exists():
        print(f"Error: CSV file not found at {csv_path}")
        return
    
    try:
        # Create database and schema
        conn = create_database()
        
        # Load data from CSVs
        load_csv_data(conn, str(csv_path))
        
        # Verify data was loaded
        cursor = conn.cursor()
        cursor.execute("SELECT COUNT(*) FROM samples")
        sample_count = cursor.fetchone()[0]
        
        # Close connection
        conn.close()
        
    except Exception as e:
        print(f"Error: {e}")
        if 'conn' in locals():
            conn.close()



if __name__ == "__main__":
    main()

import get_jobs
import pandas as pd
import logging
import sys

logging.basicConfig(stream=sys.stderr, level=logging.INFO)
logger = logging.getLogger()

JOB_NUMBER_COL = 'job_id'
JOB_NAME_COL = 'name'
JOB_STATUS_COL = 'current_state'
job_prefixes = 'selecton'

#jobs = get_jobs.get_jobs(account='pupkoweb-users', logger=logger)

logging.info('hello')
jobs = get_jobs.get_jobs(account='pupkoweb-users', logger=logger)
if jobs: 
    results_df = pd.DataFrame(jobs)
    results_df = results_df[[JOB_NUMBER_COL, JOB_NAME_COL, 'job_state']]
    results_df = results_df[results_df[JOB_NAME_COL].str.startswith(job_prefixes)]
    #results_df[['job_state', 'reason']] = results_df['job_state'].apply(pd.Series)
    #results_df['job_state'] = results_df['job_state'].astype(str)
    #results_df['state'] = results_df['job_state'].astype(str)
    results_df['state'] = results_df['job_state'].apply(lambda x: x[0] if isinstance(x, list) and len(x) > 0 else x)
    # Ensure 'reason' exists (if missing, fill with None)
    if 'reason' not in results_df.columns:
        results_df['reason'] = None  # Create an empty column
    #results_df['current_state'] = results_df['job_state'].apply(lambda x: ','.join(map(str, x)))results_df['current_state'] = results_df['job_state']
    results_df['current_state'] = results_df['state']
    del results_df['job_state']
    print (results_df)

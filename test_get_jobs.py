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
    results_df = results_df[[JOB_NUMBER_COL, JOB_NAME_COL, 'state']]
    results_df = results_df[results_df[JOB_NAME_COL].str.startswith(job_prefixes)]
    if not results_df.empty:
        results_df[['state', 'reason']] = results_df['state'].apply(pd.Series)
        results_df['current_state'] = results_df['state'].apply(lambda x: ','.join(map(str, x)))
    print (results_df)

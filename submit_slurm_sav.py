#!/usr/bin/python3
from time import time
from random import randint
import os
import sys
import requests
from os.path import normpath, basename

current_user = "selecton"
api_key = "gl0bl4ng_ThGyKKBGkkLGBw7Ja42O9Vo_JFuXbgM1CX_4edr7NPu5e8xjHweHwp_D7k"

# Base URL for authentication and token generation
base_url_auth = 'https://slurmtron.tau.ac.il'
#base_url_auth = 'https://slurmtron-pt.tau.ac.il'
generate_token_url = f"{base_url_auth}/slurmapi/generate-token/"

def generate_jwt_token(current_user, api_key):

    """
    Retrieves an API token for SLURM REST API access.

    Parameters:
    url (str): The URL endpoint for obtaining the API token.
    username (str): The username of the user requesting the token.
    api_key (str): The API key provided by the HPC team.

    Returns:
    str: The API token if the request is successful.

    Raises:
    Exception: If the request fails with a non-200 status code.
    """

    payload = {
        'username': current_user,
        'api_key': api_key
    }
    response = requests.post(generate_token_url, data=payload)

    if response.status_code == 200:
        return response.json()  # Assuming the token is returned in JSON format
    else:
        raise Exception(f"Error: {response.status_code}, {response.text}")

def submit_job_to_Q(wd, cmd, prefix):

    #current_user = getpass.getuser()
    # api url
    base_url = f"{base_url_auth}/slurmrestd"
    # auth token
    jwt_token = generate_jwt_token(current_user, api_key)['SlurmJWT']

    # job submission url
    job_url = f'{base_url}/slurm/v0.0.40/job/submit'
    # Auth Headers
    headers = {
        'X-SLURM-USER-NAME': current_user,
        'X-SLURM-USER-TOKEN': jwt_token
        }
        
    jobID = basename(normpath(wd))
    jobName = f'{prefix}_{jobID}'
    
    jobs_request = requests.post(
        job_url,
        headers=headers,
        json={
            "script": "#!/bin/bash\ncd %s\n%s\n" %(wd,cmd),
            "job": {

                "partition": "pupkoweb",
                "tasks": 1,
                "name": jobName,
                "account": "pupkoweb-users",
                "nodes": "1",
                             # how much CPU you need
                 "cpus_per_task": 4,
                             # How much Memory you need per node, in MB
                 "memory_per_node": {
                     "number": 6144,
                     "set": True,
                     "infinite": False
                     },
                             # List of nodes where the job must be allocated (uncomment the below 3 lines, and specify node name)
                 # "required_nodes": [
                 #     "Node_Name"
                 # ],
                 #"standard_input": "/dev/null/",
                 "current_working_directory": "/tmp/",
                 "standard_output": wd + "/output.txt",
                 "standard_error": wd + "/error.txt",
                 "environment": [
                    "PATH=$PATH:/bin:/usr/bin/:/usr/local/bin/:/usr/sbin/:/powerapps/share/centos7/perl/perl-5.28.1/bin"
                     ],
                 },
    })
    
    jobs_result = jobs_request.json()
    if 'result' in jobs_result:
        if 'job_id' in jobs_result['result']:
            return (str(jobs_result['result']['job_id']))

    return ''

def get_job_status(job_id):

    #current_user = getpass.getuser()
    # api url
    base_url = f"{base_url_auth}/slurmrestd"
    # auth token
    jwt_token = generate_jwt_token(current_user, api_key)['SlurmJWT']

    # job submission url
    job_url = f'{base_url}/slurm/v0.0.40/job'
    # Auth Headers
    headers = {
        'X-SLURM-USER-NAME': current_user,
        'X-SLURM-USER-TOKEN': jwt_token
        }
    
    response = requests.get(f"{job_url}/{job_id}", headers=headers)

    if response.status_code == 200:
        status = response.json()['jobs'][0]['job_state'][0]
    else:
        status = None

    return status

'''
f_cmds = sys.argv[1]
with open (f_cmds, "r") as f:
    lines = f.readlines()

submit_job_to_Q(lines[0].strip(), lines[1].strip(), lines[2].strip())
'''

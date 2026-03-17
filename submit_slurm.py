#!/usr/bin/python3

import requests
import logging
import sys
from os.path import normpath, basename

current_user = "selecton"
api_key = "GWGLIU9dmHI0H3z3e9oEYXDoM-iduzIW8y_qOAdHgsJQM1643QlNtidOn7VYp3jfdeI"

logger = logging.getLogger(__name__)

job_submit_url = "https://saw.tau.ac.il/slurmapi/job/submit/"
SLURMAPI_BASE = "https://saw.tau.ac.il/slurmapi"

def submit_job_to_Q(wd, cmd, prefix):
    # Auth Headers
    headers = {
        "Authorization": f"Bearer {api_key}",
        "X-USERNAME": current_user,
    }

    jobID = basename(normpath(wd))
    jobName = f'{prefix}_{jobID}'
    payload = {
        "script": f"cd {wd}\n{cmd}\n",
        "partition": "pupko-pool",
        "tasks": 1,
        "name": jobName,
        "account": "pupko-users_v2",
        "nodes": 1,
        "qos": "owner",
        "cpus_per_task": 8,
        "memory_per_node": 6144,
        "standard_output": f"{wd}/output.txt",
        "standard_error": f"{wd}/error.txt",
        "current_working_directory": wd,
        "environment": [
            "PATH=/powerapps/share/bin:/usr/local/bin:/usr/bin:/usr/local/sbin:/usr/sbin:/usr/local.cc/bin:/mathematica/vers/11.2",
            "LD_LIBRARY_PATH=/usr/lib64/atlas:/usr/lib64/mysql:/lib:/lib64:/lib/sse2:/lib/i686:/lib64/sse2:/lib64/tls",
        ],
    }

    jobs_request = requests.post(job_submit_url, headers=headers, json=payload)
    jobs_request.raise_for_status()

    jobs_result = jobs_request.json()
    if 'job_id' in jobs_result:
        return str(jobs_result['job_id'])
   
    return ''


def get_job_status(job_id):
    """
    Query SAW slurmapi for job status.
    Returns a string like 'PENDING', 'RUNNING', 'COMPLETED', etc., or None on error.
    """
    headers = {
        "Authorization": f"Bearer {api_key}",
        "X-USERNAME": current_user,
    }

    job_status_url = f"{SLURMAPI_BASE}/job/{job_id}/"

    try:
        resp = requests.get(job_status_url, headers=headers)
    except requests.RequestException as e:
        logger.error("Error calling %s: %s", job_status_url, e)
        return None

    if not resp.ok:
        logger.warning(
            "get_job_status(%s) failed: %s %s",
            job_id, resp.status_code, resp.text[:500]
        )
        return None

    data = resp.json()

    # Try a few plausible response shapes

    # 1) { "job_state": "RUNNING", ... }
    if "job_state" in data:
        state = data["job_state"]
    # 2) { "job": { "job_state": "RUNNING", ... } }
    elif "job" in data and isinstance(data["job"], dict):
        state = data["job"].get("job_state")
    # 3) slurmrestd-like { "jobs": [ { "job_state": ["RUNNING"] } ] }
    elif "jobs" in data and data["jobs"]:
        job = data["jobs"][0]
        state = job.get("job_state") or job.get("state")
    else:
        return None

    # job_state might be ["RUNNING"] instead of "RUNNING"
    if isinstance(state, list) and state:
        state = state[0]

    return state

if __name__ == "__main__":
    jobId = sys.argv[1]
    prefix = sys.argv[2]
    wd = f'/selecton/results/{jobId}/'
    if prefix == 'get_job_status':
        ans = get_job_status(jobId)
    elif prefix == 'selecton':
        cmd = f'perl /selecton/site/pipeline/selecton_run_calc.pl {wd} input.data form.data'
        ans = submit_job_to_Q(wd, cmd, prefix)
    else:
        cmd = f'perl /selecton/site/pipeline/statTest_flask.pl {wd} input.data form.data'
        ans = submit_job_to_Q(wd, cmd, prefix)
    print(ans)
    
import requests
import api_secrets
import sys 

current_user = "selecton"
ACCOUNT_NAME = "pupko-users_v2" 
PARTITION = 'pupko-pool'

SLURMAPI_BASE = "https://saw.tau.ac.il/slurmapi"   # new SAW base


def get_jobs(account=None, cluster=None, logger=None):
    """
    Retrieves jobs via TAU SAW slurmapi.

    Parameters:
        account (str): Slurm account to filter by (optional).
        cluster (str): Cluster name to filter by (optional).
        logger: Optional logger to report errors.

    Returns:
        list | None: List of job dicts (if successful) or None on error.
    """
    params = {}
    if account:
        params["account"] = account
    if cluster:
        params["cluster"] = cluster
    else:
        params["partition"] = PARTITION

    # SAW-style auth (same as your job_submit_to_Q)
    headers = {
        "Authorization": f"Bearer {api_secrets.API_KEY}",
        "X-USERNAME": current_user,
    }

    # Likely SAW endpoint for listing jobs
    # (similar style to: /slurmapi/job/<job_id>/ and /slurmapi/job/submit/)
    url = f"{SLURMAPI_BASE}/jobs/"

    #print('calling requests.get')
    try:
        response = requests.get(url, headers=headers, params=params)
        #print(f'called requests.get. response={response.status_code}')
    except requests.RequestException as e:
        if logger:
            logger.error("Failed to call %s: %s", url, e)
        #print("Failed to call %s: %s", url, e)
        return None

    #print(response.json())
    if response.status_code == 200:
        data = response.json()

        # Try a couple of possible shapes
        if isinstance(data, dict):
            # slurmrestd-like: {"jobs": [...]}
            jobs = data.get("jobs")

            # or some SAW implementations may return directly a list
            if jobs is None and isinstance(data.get("job"), list):
                jobs = data["job"]
            elif jobs is None and isinstance(data.get("job"), dict):
                jobs = [data["job"]]
        elif isinstance(data, list):
            # pure list of jobs
            jobs = data
        else:
            jobs = None

        return jobs
    else:
        if logger:
            logger.error(
                "Failed to retrieve jobs. Status Code: %s, Message: %s",
                response.status_code,
                response.text[:500],
            )
        return None

if __name__ == "__main__":
    ans = get_jobs()
    print (ans)
def prepare(wd_path):

    import shutil
    import os
    import sys
    import logging
    logging.basicConfig(level=logging.INFO)
    logger = logging.getLogger('main')

    webserver_name = os.path.abspath('./').split('/')[-2]
    running_number = os.path.abspath('./').split('/')[-1]

    sys.path.insert(0, f'/bioseq/{webserver_name}/')
    from CONSTANTS import RELOAD_TAGS, RESULT_WEBPAGE_NAME, WEBSERVER_NAME

    logger.info(f'Preparing {running_number} folder of {webserver_name} for rerunning...')
    try:
        shutil.rmtree(f'{wd_path}/error.txt')
        logger.info(f'Error file was deleted!')
    except:
        logger.warning(f'No error file to delete was found.')

    try:
        shutil.rmtree(f'{wd_path}/outputs')
        logger.info(f'outputs were deleted!')
    except:
        logger.warning(f'No outputs dir to delete was found.')

    html_path = os.path.join(wd_path, RESULT_WEBPAGE_NAME)
    with open(html_path) as f:
        html_content = ''
        for line in f:
            html_content += line
            if line.startswith('<!--result-->'):
                break

    html_content = html_content.replace('FAILED', 'RUNNING')
    html_content = html_content.replace('QUEUED', 'RUNNING')
    html_content = html_content.replace('FINISHED', 'RUNNING')
    if 'progress-bar-striped active' not in html_content:
        html_content = html_content.replace('progress-bar-striped', 'progress-bar-striped active')
    while f'<!--{RELOAD_TAGS}-->' in html_content:
        # maybe there is a double comment etc.. <!--<!--RELOAD_TAGS-->-->
        html_content = html_content.replace(f'<!--{RELOAD_TAGS}-->', RELOAD_TAGS)

    with open(html_path, 'w') as f:
        f.write(html_content)

    logger.info(f'{html_path} was reverted!')


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('wd_path', help=f"A path to a working dir of the web server's job.\n"
                                        f"E.g., /bioseq/data/results/sincopa/158875031326946667844691750504")
    args = parser.parse_args()

    prepare(args.wd_path)

import logging
import os
import datetime

logging_file_name = os.path.join('/lsweb/josef_sites/selecton/logs', datetime.datetime.now().strftime('%Y_%m_%d_%H_%M.log'))
FORMAT = '%(asctime)s[%(levelname)s][%(filename)s][%(funcName)s]: %(message)s'
formatter = logging.Formatter('%(asctime)s[%(levelname)s][%(filename)s:%(lineno)d][%(funcName)s]: %(message)s')
logging.basicConfig(filename = logging_file_name, level=logging.INFO, format=FORMAT)
logger = logging.getLogger('main')

logger.info('test logger')
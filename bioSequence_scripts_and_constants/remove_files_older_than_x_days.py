# importing the required modules
import os
import shutil
import time


# main function
def main(path, maximal_days_to_keep, file_extensions_to_skip):

    print(f'File extensions to ignore: {file_extensions_to_skip}')

    # initializing the count
    deleted_folders_count = 0
    deleted_files_count = 0

    # converting maximal_days_to_keep to seconds
    # time.time() returns current time in seconds
    age_in_seconds = time.time() - (maximal_days_to_keep * 24 * 60 * 60)

    # checking whether the file is present in path or not
    if os.path.exists(path):

        # iterating over each and every folder and file in the path
        for root_folder, folders, files in os.walk(path):

            # checking folder from the root_folder
            for folder in folders:
		
                # folder full path
                folder_path = os.path.join(root_folder, folder)

                if root_folder == path and not folder.startswith(tuple('1234567890')):
                    # delete only "regular folders" (i.e., with a numeric running number) within the path provided as input
                    print(f'Skipping non-regular folder {folder_path}')
                    continue

                # comparing with the maximal_days_to_keep
                if age_in_seconds > get_file_or_folder_age_in_seconds(folder_path):
                    # invoking the remove_folder function
                    remove_folder(folder_path)
                    deleted_folders_count += 1  # incrementing count

            # checking the current directory files
            for file in files:

                file_extension = file.split('.')[-1]
                if file_extension in file_extensions_to_skip:
                    continue

                # file full path
                file_path = os.path.join(root_folder, file)

                if root_folder == path and not file.startswith(tuple('1234567890')):
                    # delete only ER and OU log files (i.e., with a numeric prefix) within the path provided as input
                    print(f'Skipping non-regular file {file_path}')
                    continue

                # comparing the maximal_days_to_keep
                if age_in_seconds > get_file_or_folder_age_in_seconds(file_path) or (root_folder == path and file_path.endswith(('OU', 'ER'))):
                    # invoking the remove_file function
                    remove_file(file_path)
                    deleted_files_count += 1  # incrementing count

    else:

        # file/folder is not found
        print(f'"{path}" is not found')
        deleted_files_count += 1  # incrementing count

    print(f"Total folders deleted: {deleted_folders_count}")
    print(f"Total files deleted: {deleted_files_count}")


def remove_folder(path):

    # removing the folder
    if not shutil.rmtree(path):

        # success message
        print(f"{path} was removed successfully")

    else:

        # failure message
        print(f"Unable to delete the {path}")


def remove_file(path):

    # removing the file
    if not os.remove(path):

        # success message
        print(f"{path} is removed successfully")

    else:

        # failure message
        print(f"Unable to delete the {path}")


def get_file_or_folder_age_in_seconds(path):
    # getting ctime of the file/folder
    # time will be in seconds
    ctime = os.stat(path).st_ctime

    # returning the time
    return ctime


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('path_to_delete', help='A path to a directory in which old files/folders will be deleted',
                        type=lambda path: path if os.path.exists(path) else parser.error(f'{path} does not exist!'))
    parser.add_argument('maximal_days_to_keep', help='files/folders older than maximal_days_allowed will be deleted',
                        type=int)
    parser.add_argument('-s', '--skip_extensions', default='pbs,cmds,txt',
                        help='comma separated str of file extensions to keep (no matter how old they are)')

    args = parser.parse_args()

    main(args.path_to_delete, args.maximal_days_to_keep, args.skip_extensions.split(','))

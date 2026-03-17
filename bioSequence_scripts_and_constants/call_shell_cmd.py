#!/powerapps/share/centos7/Python-3.6.7/bin/python

from sys import argv
from subprocess import call

if __name__ == '__main__':
	call( argv[1], shell = True)

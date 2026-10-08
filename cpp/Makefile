
UNAME := $(shell uname)

ifeq ($(UNAME), Darwin)
	include Makefile.macos
endif
ifeq ($(UNAME), Linux)
	include Makefile.linux
endif

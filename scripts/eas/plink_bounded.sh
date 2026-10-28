#!/usr/bin/env bash
exec plink "$@" --threads 2 --memory 12000

"""Strict Stage34 joint oscillation cover replay."""
import stage34_oscillation_independent as independent
KIND=independent.KIND
root_box=independent.root_box

def validate_adjacent(record,left_marker,right_marker):
    return independent.validate_adjacent(record,left_marker,right_marker,'pairs')

def bound(record,box,left_marker,right_marker):
    return independent.bound(record,box,left_marker,right_marker,'pairs')

def verify(record,require_complete=False):
    return independent.verify(record,require_complete,'pairs')

def verify_file(path,require_complete=False):
    return independent.verify_file(path,require_complete,'pairs')

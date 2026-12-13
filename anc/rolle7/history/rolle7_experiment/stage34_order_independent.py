"""Strict Stage34 ordinary oscillation cover replay."""
import stage34_oscillation_independent as independent
KIND=independent.KIND
root_box=independent.root_box

def validate_adjacent(record,left_marker,right_marker):
    return independent.validate_adjacent(record,left_marker,right_marker,'order')

def bound(record,box,left_marker,right_marker):
    return independent.bound(record,box,left_marker,right_marker,'order')

def verify(record,require_complete=False):
    return independent.verify(record,require_complete,'order')

def verify_file(path,require_complete=False):
    return independent.verify_file(path,require_complete,'order')

"""Discover extensions for consideration with the other typed edit opportunities."""
from r06_recovery_policy import eligible_recovery


def recovery_opportunity(state, parent):
    if any(r.get('operation') == 'automatic_recovery' and r.get('parent') == parent['id']
           for r in state['records']):
        return None
    evidence = eligible_recovery(parent['input'], parent['feedback'])
    if evidence:
        return {'operation':'automatic_recovery', 'process':'thermal_recovery',
                'source':'declared_reservoirs', 'relevant':evidence['feedback_relevant'],
                'basis':'ordered thermal reservoirs, electrical storage and declared boundary power',
                'feedback_evidence':evidence}
    return None

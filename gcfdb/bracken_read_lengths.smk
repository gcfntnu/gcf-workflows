# Supported Bracken distributions for the configured classification database.
def bracken_read_lengths(provider, assembly):
    if provider == 'langmead' and assembly.startswith('k2'):
        return [50, 75, 100, 150, 200, 250, 300]
    return [100, 150, 200, 250]

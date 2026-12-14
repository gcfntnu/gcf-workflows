from decimal import Decimal, InvalidOperation


def fragment_integer(row, field, default):
    value = row.get(field)
    if not value or value == 'NA':
        return default
    try:
        number = Decimal(value)
        if number.is_finite() and number == number.to_integral_value():
            return int(number)
    except InvalidOperation:
        pass
    raise ValueError(f"Sample {row['Sample_ID']!r}: {field} must be an integer, got {value!r}")

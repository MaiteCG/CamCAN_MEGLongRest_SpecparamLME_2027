def example_helper_function(data):
    # This function processes the input data and returns a modified version.
    processed_data = [d * 2 for d in data]  # Example processing: doubling each element
    return processed_data

def format_data(data):
    # This function formats the input data into a string representation.
    return ', '.join(map(str, data))  # Example formatting: joining elements with a comma

def validate_data(data):
    # This function checks if the input data meets certain criteria.
    return all(isinstance(d, (int, float)) for d in data)  # Example validation: all elements must be numbers
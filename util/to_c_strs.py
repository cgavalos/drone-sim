import sys

_, file = sys.argv

with open(file, 'r') as fp:
    print('#ifndef VERTEX_HPP_')
    print('#define VERTEX_HPP_')
    print()
    print('char vertex_source[] =')
    
    for line in fp.read().split('\n'):
        print(f'"{line}"')
    
    print(';')
    print()
    print('#endif')
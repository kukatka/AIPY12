cmake_minimum_required(VERSION 3.10)
project(IscwsaErrorModel)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Находим зависимости
find_package(Eigen3 REQUIRED)
find_package(yaml-cpp REQUIRED)

# Добавляем исполняемый файл
add_executable(iscwsa_test
    main.cpp
    iscwsa_error_model.cpp
    iscwsa_tool_errors.cpp
)

# Линкуем библиотеки
target_link_libraries(iscwsa_test
    Eigen3::Eigen
    yaml-cpp
)

# Опции компиляции
target_compile_options(iscwsa_test PRIVATE
    -Wall
    -Wextra
    -O2
)

# Копируем YAML файлы в build directory
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/models DESTINATION ${CMAKE_CURRENT_BINARY_DIR})
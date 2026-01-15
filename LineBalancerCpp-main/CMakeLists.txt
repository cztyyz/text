cmake_minimum_required(VERSION 3.10)
project(LineBalancerCpp)


include_directories(D:/Cplex/cplex/include)
include_directories(D:/Cplex/cpoptimizer/include)
include_directories(D:/Cplex/concert/include) 
link_directories(D:/Cplex/cplex/lib/x64_windows_msvc14/stat_mda)
link_directories(D:/Cplex/cpoptimizer/lib/x64_windows_msvc14/stat_mda) 
link_directories(D:/Cplex/concert/lib/x64_windows_msvc14/stat_mda)


# for emacs completion
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
# for grouping into folders
set_property(GLOBAL PROPERTY USE_FOLDERS ON)
# cpp standard
set(CMAKE_CXX_STANDARD 11)
set(CMAKE_CXX_STANDARD_REQUIRED True)
# threads
set(THREADS_PREFER_PTHREAD_FLAG OFF)
find_package(Threads REQUIRED)
# project files
file(GLOB_RECURSE header_files EvoloCpp/*.h EvoloCppBinaryArrayProblem/*.h 
EvoloCppSALBPI/*.h EvoloCppSALBPII/*.h EvoloCppStochasticALBPI/*.h
EvoloCppTALBPI/*.h EvoloCppTALBPII/*.h EvoloCppMultimannedALBPI/*.h 
EvoloCppCobotALBPII/*.h EvoloCppCobotTALBPII/*.h
EvoloCppDLBPI/*.h EvoloCppPartialDLBPI/*.h 
EvoloCppSequenceDependentDLBPI/*.h EvoloCppTwoSidedDLBPI/*.h
)
file(GLOB_RECURSE source_files EvoloCpp/*.cpp EvoloCppBinaryArrayProblem/*.cpp 
EvoloCppSALBPI/*.cpp EvoloCppSALBPII/*.cpp EvoloCppStochasticALBPI/*.cpp 
EvoloCppTALBPI/*.cpp EvoloCppTALBPII/*.cpp EvoloCppMultimannedALBPI/*.cpp 
EvoloCppCobotALBPII/*.cpp EvoloCppCobotTALBPII/*.cpp
EvoloCppDLBPI/*.cpp EvoloCppPartialDLBPI/*.cpp 
EvoloCppSequenceDependentDLBPI/*.cpp EvoloCppTwoSidedDLBPI/*.cpp
)
# file(GLOB_RECURSE main_files EvoloCpp_examples/*.cpp EvoloCppBinaryArrayProblem_examples/*.cpp
# EvoloCppSALBPI_examples/*.cpp EvoloCppSALBPII_examples/*.cpp EvoloCppStochasticALBPI_examples/*.cpp
# EvoloCppTALBPI_examples/*.cpp EvoloCppTALBPII_examples/*.cpp EvoloCppMultimannedALBPI_examples/*.cpp
# EvoloCppCobotALBPII_examples/*.cpp EvoloCppCobotTALBPII_examples/*.cpp
# EvoloCppDLBPI_examples/*.cpp EvoloCppPartialDLBPI_examples/*.cpp
# EvoloCppSequenceDependentDLBPI_examples/*.cpp EvoloCppTwoSidedDLBPI_examples/*.cpp
# )
file(GLOB_RECURSE main_files 
EvoloCppSALBPI_examples/*.cpp
EvoloCppCobotALBPII_examples/*.cpp EvoloCppCobotTALBPII_examples/*.cpp
EvoloCppStochasticALBPI_examples/*.cpp
)

list(REMOVE_ITEM source_files ${main_files})

# get header directories based on location of headers
macro(get_header_directories return_list)
  file(GLOB_RECURSE new_list EvoloCpp/*.h EvoloCppBinaryArrayProblem/*.h  
  EvoloCppSALBPI/*.h EvoloCppSALBPII/*.h EvoloCppStochasticALBPI/*.h 
  EvoloCppTALBPI/*.h EvoloCppTALBPII/*.h EvoloCppMultimannedALBPI/*.h 
  EvoloCppCobotALBPII/*.h EvoloCppCobotTALBPII/*.h
  EvoloCppDLBPI/*.h EvoloCppPartialDLBPI/*.h 
  EvoloCppSequenceDependentDLBPI/*.h EvoloCppTwoSidedDLBPI/*.h
  )
  set(dir_list "")
  foreach(file_path ${new_list})
    get_filename_component(dir_path ${file_path} PATH)
    set(dir_list ${dir_list} ${dir_path})
  endforeach()
  list(REMOVE_DUPLICATES dir_list)
  set(${return_list} ${dir_list})
endmacro()
# include header directories
get_header_directories(include_dirs)
include_directories(${include_dirs})
# foreach(dir IN LISTS include_dirs)
#   message("${dir}")
# endforeach()
# static library
set(library_target jmetal)
add_library(${library_target} STATIC ${source_files} ${header_files}  )
target_link_libraries(${library_target} PRIVATE Threads::Threads)
target_compile_options(${library_target} PRIVATE -fPIC)
if(MSVC) # ignore function must return a value on MSCV
  target_compile_options(${library_target} PRIVATE /w34716)
endif()
install(TARGETS ${library_target} DESTINATION lib)
install(FILES ${header_files} DESTINATION include)
# build main files
foreach(main_program ${main_files})
  # NAME_WE stands for "name without extension"
  get_filename_component(main_target ${main_program} NAME_WE)
  add_executable(${main_target} ${main_program})

  target_compile_definitions(${main_target} PUBLIC "NDEBUG")
  target_compile_definitions(${main_target} PUBLIC "_CONSOLE")
  target_compile_definitions(${main_target} PUBLIC "IL_STD")
  target_link_libraries(${main_target} D:/Cplex/cplex/lib/x64_windows_msvc14/stat_mda/cplex2211.lib)
  target_link_libraries(${main_target} D:/Cplex/cplex/lib/x64_windows_msvc14/stat_mda/ilocplex.lib)
  target_link_libraries(${main_target} D:/Cplex/cpoptimizer/lib/x64_windows_msvc14/stat_mda/cp.lib)
  target_link_libraries(${main_target} D:/Cplex/concert/lib/x64_windows_msvc14/stat_mda/concert.lib)

  target_link_libraries(${main_target} ${library_target})
  set_target_properties(${main_target}
    PROPERTIES
    PROJECT_LABEL "${main_target}"
    FOLDER "main")
  install(TARGETS ${main_target} DESTINATION bin) 
endforeach()



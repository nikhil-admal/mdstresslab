enable_testing()

configure_file(systems.data systems.data COPYONLY)
add_executable(testRigidity testRigidity.cpp)
target_link_libraries(testRigidity MDStressLab++)

add_test(TestRigidity testRigidity)

# BUILD LIBRARY 
file(GLOB SRC "*.cpp" ) 
include_directories($ENV{ITERATEKT}/src)

add_library(ITERATEKT SHARED ${SRC})
target_link_libraries( ITERATEKT ROOT::Core ROOT::MathMore ROOT::Matrix ROOT::RIO ROOT::Rint ROOT::Gpad ROOT::Hist)
target_link_libraries( ITERATEKT ${Boost_LIBRARIES} )
target_link_libraries( ITERATEKT ${JPACUTILS} )

install( TARGETS ITERATEKT
         LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
         ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR} )

# BUILD EXECUTABLE
add_executable( iterateKT "cling/iterateKT.cpp" )
target_link_libraries( iterateKT ROOT::Core ROOT::MathMore ROOT::Matrix ROOT::RIO ROOT::Rint )
target_link_libraries( iterateKT ITERATEKT )
target_link_libraries( iterateKT ${JPACUTILS} )
target_link_libraries( iterateKT ${Boost_LIBRARIES} )
# Подкачиваем и автоматчески собираем актуальную версию googletest
include(CTest)
include(FetchContent)
message("-- Fetching Googletest")
FetchContent_Declare(
  googletest
  GIT_REPOSITORY https://github.com/google/googletest
  GIT_TAG v1.17.0
)
FetchContent_MakeAvailable(googletest)
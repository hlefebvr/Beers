// -----------------------------------------------------------------------------
/// @file
/// @brief  File handling class
///
/// @author  Martin Schmidt
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef FILE_HANDLING_CCT
#define FILE_HANDLING_CCT 1

// ----------------------------------------------------------------------------
// includes
// ----------------------------------------------------------------------------
#include <fstream>
#include <iostream>


// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

namespace bilevel_solver
{

  namespace util
  {
    /**
     * @struct  File_Handling.
     * @brief   Basic file handling class.
     */
    struct File_Handling
    {

      /**
       *  @brief  Delete empty constructor.
       */
      File_Handling() = delete;

      static
      void
      check_arguments(int argc)
      {
	if (argc <= 1)
	  {
	    std::cout << "No instance specified." << std::endl;
	    exit(1); // should be safe to simply exit here
	  }
	else if (argc >= 3)
	  {
	    std::cout << "Too many arguments." << std::endl;
	    exit(1); // should be safe to simply exit here
	  }
      }

      static
      bool
      fexists(const std::string& name)
      {
        std::ifstream f(name.c_str());
	return f.good();
      }

      static
      std::string
      get_mps_filename(const std::string& input_path)
      {
	if (fexists(input_path + std::string(".mps")))
	  {
	    return input_path + std::string(".mps");
	  }
	else if (fexists(input_path + std::string(".mps.gz")))
	  {
	    return input_path + std::string(".mps.gz");
	  }
	else
	  {
	    std::cout << "Instance not found." << std::endl;;
	    exit(1); // should be safe to simply exit here
	  }
      }

      static
      std::string
      get_mps_ending(const std::string& input_path)
      {
	if (fexists(input_path + std::string(".mps")))
	  {
	    return std::string(".mps");
	  }
	else if (fexists(input_path + std::string(".mps.gz")))
	  {
	    return std::string(".mps.gz");
	  }
	else
	  {
	    std::cout << "Instance not found." << std::endl;;
	    exit(1); // should be safe to simply exit here
	  }
      }


      static
      std::string
      get_aux_filename(const std::string& input_path)
      {
	std::string aux_filename = input_path + std::string(".aux");
	if (not fexists(aux_filename))
	  {
	    std::cout << "Auxfile not found." << std::endl;
	    exit(1); // should be safe to simply exit here
	  }
	return aux_filename;
      }

    }; // struct File_Handling

  } // namespace util

} // namespace bilevel_solver

#endif // FILE_HANDLING_CCT


// Local Variables:
// mode:C++
// End:

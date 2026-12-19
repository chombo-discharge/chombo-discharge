/*
 * SPDX-FileCopyrightText: 2026 SINTEF Energy Research
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

/**
 * @file   CD_Expression.H
 * @brief  Declaration of a compiled expression.
 * @author Robert Marskar
 */

#ifndef CD_EXPRESSION_H
#define CD_EXPRESSION_H

// Std includes
#include <string>
#include <utility>
#include <vector>

// Our includes
#include <CD_OperatorTable.H>
#include <CD_NamespaceHeader.H>

/**
 * @brief An expression of variables, parameters and constants, compiled for evaluation at many points.
 * @details The grammar, from the loosest binding to the tightest:
 *
 *     a || b                 logical or
 *     a && b                 logical and
 *     a < b, <=, >, >=, ==, !=   comparison, one per term
 *     a + b, a - b           sum and difference
 *     a * b, a / b           product and quotient
 *     -a, +a, !a             unary minus, plus and logical not
 *     a ^ b                  power, binding to the right
 *     f(a, b), name, 1.5E-3, (a)
 *
 * Comparisons and logical operators give 1 or 0, and a value is true where it is not 0. A name is letters, digits and
 * underscores, and may be qualified with dots (stepper.field.E). It names a variable bound by the caller, a parameter
 * or a constant; a vector variable's component is selected with .x, .y or .z.
 *
 * Every value is a scalar or a vector of three components; in 2D the third component is 0. Arithmetic on a scalar and
 * a vector applies the scalar to each component, and so do the functions of scalars. Shapes are checked when the
 * expression is compiled. Arithmetic follows IEEE rules: a division by zero gives an infinity or NaN.
 *
 * The expression is compiled to a list of instructions on scalars, which is evaluated at a batch of n points at once:
 * n = 1 for one point, or the cells of a box. A point gives the same result in a batch of any size.
 */
class Expression
{
public:
  /**
   * @brief Shape of a value.
   */
  using Shape = OperatorTable::Shape;

  /**
   * @brief A variable bound by the caller: its name and shape.
   */
  using Variable = std::pair<std::string, Shape>;

  /**
   * @brief Disallowed constructor.
   */
  Expression() = delete;

  /**
   * @brief Compile an expression. Stops the run with the error if the expression is not valid.
   * @param[in] a_text      Expression.
   * @param[in] a_table     Functions, constants and parameters.
   * @param[in] a_variables Variables, in the order their values are passed to evaluate().
   */
  Expression(const std::string& a_text, const OperatorTable& a_table, const std::vector<Variable>& a_variables);

  /**
   * @brief Destructor.
   */
  virtual ~Expression() noexcept;

  /**
   * @brief Check an expression.
   * @param[in] a_text      Expression.
   * @param[in] a_table     Functions, constants and parameters.
   * @param[in] a_variables Variables.
   * @return An empty string if the expression is valid, and the error otherwise.
   */
  static std::string
  validate(const std::string& a_text, const OperatorTable& a_table, const std::vector<Variable>& a_variables);

  /**
   * @brief Get the expression text.
   * @return The text.
   */
  const std::string&
  text() const noexcept;

  /**
   * @brief Get the shape of the result.
   * @return The shape.
   */
  Shape
  shape() const noexcept;

  /**
   * @brief Get the variables the expression uses, in the order they were bound.
   * @return The names of the variables.
   */
  std::vector<std::string>
  usedVariables() const;

  /**
   * @brief Get the number of values one point takes: one per scalar variable and three per vector variable, in the
   * order the variables were bound.
   * @return The number of values.
   */
  int
  numInputs() const noexcept;

  /**
   * @brief Evaluate a scalar expression at one point.
   * @param[in] a_inputs Values of the variables: numInputs() values.
   * @return The value.
   */
  Real
  evaluate(const Real* a_inputs) const;

  /**
   * @brief Evaluate at a batch of points.
   * @param[in]  a_inputs  For each of the numInputs() values, a pointer to its value at the n points.
   * @param[out] a_outputs For each component of the result (one or three), a pointer to its value at the n points.
   * @param[in]  a_n       Number of points.
   */
  void
  evaluate(const Real* const* a_inputs, Real* const* a_outputs, const int a_n) const;

protected:
  /**
   * @brief Instruction codes.
   */
  enum class Code
  {
    Value,
    Input,
    Copy,
    Add,
    Sub,
    Mul,
    Div,
    Neg,
    Not,
    Less,
    LessEqual,
    Greater,
    GreaterEqual,
    Equal,
    NotEqual,
    And,
    Or,
    Select,
    Unary,
    Binary
  };

  /**
   * @brief One instruction on scalar registers.
   */
  struct Instruction
  {
    /**
     * @brief Instruction code.
     */
    Code code;

    /**
     * @brief Register the result is written to.
     */
    int destination;

    /**
     * @brief First operand: a register, or the input index of an Input instruction.
     */
    int a;

    /**
     * @brief Second operand register, or -1.
     */
    int b;

    /**
     * @brief Third operand register, or -1.
     */
    int c;

    /**
     * @brief Value of a Value instruction.
     */
    Real value;

    /**
     * @brief Function of a Unary instruction.
     */
    Real (*unary)(Real);

    /**
     * @brief Function of a Binary instruction.
     */
    Real (*binary)(Real, Real);
  };

  /**
   * @brief Expression text.
   */
  std::string m_text;

  /**
   * @brief Shape of the result.
   */
  Shape m_shape;

  /**
   * @brief The bound variables.
   */
  std::vector<Variable> m_variables;

  /**
   * @brief Whether each bound variable is used.
   */
  std::vector<bool> m_used;

  /**
   * @brief Number of values one point takes.
   */
  int m_numInputs;

  /**
   * @brief Number of registers.
   */
  int m_numRegisters;

  /**
   * @brief Registers holding the components of the result.
   */
  std::vector<int> m_result;

  /**
   * @brief The instructions.
   */
  std::vector<Instruction> m_instructions;

  /**
   * @brief Position of the parser in the text.
   */
  std::size_t m_position;

  /**
   * @brief Bind the variables and text without compiling.
   * @param[in] a_variables Variables.
   * @param[in] a_text      Expression.
   */
  Expression(const std::vector<Variable>& a_variables, const std::string& a_text);

  /**
   * @brief Compile the expression.
   * @param[in] a_table Functions, constants and parameters.
   * @return An empty string on success, and the error otherwise.
   */
  std::string
  compile(const OperatorTable& a_table);

  /**
   * @brief Replace the instructions whose operands are all values by the values they compute, squares by products,
   * and remove the instructions whose results are not read.
   * @details A folded value is computed by the same arithmetic as evaluate(), so the results do not change. A square
   * pow(x, 2) becomes x * x, which is how C++ compilers evaluate it.
   * @param[in] a_table Functions, constants and parameters.
   */
  void
  fold(const OperatorTable& a_table) noexcept;

  /**
   * @brief Execute one instruction at a batch of points.
   * @param[in]     a_in        Instruction.
   * @param[in,out] a_registers Registers, a_n values each.
   * @param[in]     a_inputs    Values of the inputs, one array of a_n values per input.
   * @param[in]     a_n         Number of points.
   */
  static inline void
  execute(const Instruction& a_in, Real* a_registers, const Real* const* a_inputs, const int a_n) noexcept;

  /**
   * @brief Append an instruction and return its destination register.
   * @param[in] a_code  Instruction code.
   * @param[in] a_a     First operand.
   * @param[in] a_b     Second operand.
   * @param[in] a_c     Third operand.
   * @param[in] a_value Value of a Value instruction.
   * @return The destination register.
   */
  int
  emit(const Code a_code, const int a_a, const int a_b, const int a_c, const Real a_value);

  /**
   * @brief Append an instruction applying a function of one scalar.
   * @param[in] a_function Function.
   * @param[in] a_a        Operand.
   * @return The destination register.
   */
  int
  emitUnary(Real (*a_function)(Real), const int a_a);

  /**
   * @brief Append an instruction applying a function of two scalars.
   * @param[in] a_function Function.
   * @param[in] a_a        First operand.
   * @param[in] a_b        Second operand.
   * @return The destination register.
   */
  int
  emitBinary(Real (*a_function)(Real, Real), const int a_a, const int a_b);

  /**
   * @brief Apply an instruction to each component of its operands, broadcasting scalars.
   * @param[in] a_code Instruction code.
   * @param[in] a_a    Registers of the first operand.
   * @param[in] a_b    Registers of the second operand.
   * @param[in] a_what Name of the operation, for errors.
   * @return Registers of the result.
   */
  std::vector<int>
  componentwise(const Code a_code, const std::vector<int>& a_a, const std::vector<int>& a_b, const std::string& a_what);

  /**
   * @brief Skip whitespace.
   */
  void
  skipSpace();

  /**
   * @brief Consume a token if it comes next.
   * @param[in] a_token Token.
   * @return True if the token was consumed.
   */
  bool
  accept(const std::string& a_token);

  /**
   * @brief Report an error at the current position.
   * @param[in] a_message Error.
   */
  [[noreturn]] void
  fail(const std::string& a_message) const;

  /**
   * @brief Parse a logical or, the loosest binding.
   * @param[in] a_table Functions, constants and parameters.
   * @return Registers of the value.
   */
  std::vector<int>
  parseOr(const OperatorTable& a_table);

  /**
   * @brief Parse a logical and.
   * @param[in] a_table Functions, constants and parameters.
   * @return Registers of the value.
   */
  std::vector<int>
  parseAnd(const OperatorTable& a_table);

  /**
   * @brief Parse a comparison.
   * @param[in] a_table Functions, constants and parameters.
   * @return Registers of the value.
   */
  std::vector<int>
  parseComparison(const OperatorTable& a_table);

  /**
   * @brief Parse a sum or difference.
   * @param[in] a_table Functions, constants and parameters.
   * @return Registers of the value.
   */
  std::vector<int>
  parseSum(const OperatorTable& a_table);

  /**
   * @brief Parse a product or quotient.
   * @param[in] a_table Functions, constants and parameters.
   * @return Registers of the value.
   */
  std::vector<int>
  parseProduct(const OperatorTable& a_table);

  /**
   * @brief Parse a unary operator.
   * @param[in] a_table Functions, constants and parameters.
   * @return Registers of the value.
   */
  std::vector<int>
  parseUnary(const OperatorTable& a_table);

  /**
   * @brief Parse a power.
   * @param[in] a_table Functions, constants and parameters.
   * @return Registers of the value.
   */
  std::vector<int>
  parsePower(const OperatorTable& a_table);

  /**
   * @brief Parse a number, a name, a function call or a parenthesized expression.
   * @param[in] a_table Functions, constants and parameters.
   * @return Registers of the value.
   */
  std::vector<int>
  parsePrimary(const OperatorTable& a_table);

  /**
   * @brief Compile a call of a function.
   * @param[in] a_function  The function.
   * @param[in] a_arguments Registers of the arguments.
   * @param[in] a_table     Functions, constants and parameters.
   * @return Registers of the value.
   */
  std::vector<int>
  call(const OperatorTable::Operator&       a_function,
       const std::vector<std::vector<int>>& a_arguments,
       const OperatorTable&                 a_table);

  /**
   * @brief Compile a name: a variable, a component of a vector variable, a parameter or a constant.
   * @param[in] a_name  The name.
   * @param[in] a_table Functions, constants and parameters.
   * @return Registers of the value.
   */
  std::vector<int>
  name(const std::string& a_name, const OperatorTable& a_table);
};

#include <CD_NamespaceFooter.H>

#endif

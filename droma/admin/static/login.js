const form = document.querySelector('#login-form');
const password = document.querySelector('#password');
const button = document.querySelector('#login-submit');
document.querySelector('#show-password').addEventListener('click', event => {
  password.type = password.type === 'password' ? 'text' : 'password';
  event.currentTarget.textContent = password.type === 'password' ? 'Show' : 'Hide';
});
form.addEventListener('submit', async event => {
  event.preventDefault();
  button.disabled = true;
  document.querySelector('#login-error').textContent = '';
  try {
    const response = await fetch('/admin/api/login', { method: 'POST', headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({ username: form.username.value.trim(), password: password.value,
        remember: document.querySelector('#remember').checked }) });
    const data = await response.json();
    if (!response.ok) throw new Error(data.error || 'Sign-in failed');
    password.value = '';
    location.replace('/admin/');
  } catch (error) {
    document.querySelector('#login-error').textContent = error.message || 'Cannot connect right now; try again later';
  } finally { button.disabled = false; }
});

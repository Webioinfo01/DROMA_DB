const form = document.querySelector('#login-form');
const password = document.querySelector('#password');
const button = document.querySelector('#login-submit');
document.querySelector('#show-password').addEventListener('click', event => {
  password.type = password.type === 'password' ? 'text' : 'password';
  event.currentTarget.textContent = password.type === 'password' ? '显示' : '隐藏';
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
    if (!response.ok) throw new Error(data.error || '登录失败');
    password.value = '';
    location.replace('/admin/');
  } catch (error) {
    document.querySelector('#login-error').textContent = error.message || '暂时无法连接，请稍后重试';
  } finally { button.disabled = false; }
});
